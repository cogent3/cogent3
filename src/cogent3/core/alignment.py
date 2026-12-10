from __future__ import annotations

import copy
import dataclasses
import json
import os
import pathlib
import re
import types
import warnings
from abc import ABC, abstractmethod
from collections import Counter, defaultdict
from collections.abc import Mapping
from typing import (
    TYPE_CHECKING,
    Any,
    Generic,
    Literal,
    Self,
    TypeVar,
    Union,
    cast,
    overload,
)

import numba
import numpy
import numpy.typing as npt
from scinexus.deserialise import register_deserialiser
from scinexus.io_util import atomic_write, get_format_suffixes
from scinexus.misc import extend_docstring_from, get_object_provenance
from scinexus.progress import Progress, get_progress
from typing_extensions import override

import cogent3
import cogent3._plugin as c3_plugin
import cogent3.core.alphabet as c3_alphabet
import cogent3.core.moltype as c3_moltype
import cogent3.core.sequence as c3_sequence
from cogent3._version import __version__
from cogent3.core.annotation import Feature
from cogent3.core.annotation_db import (
    AnnotatableMixin,
    AnnotationDbABC,
    FeatureDataType,
)
from cogent3.core.info import Info, info_to_metadata
from cogent3.core.location import FeatureMap, IndelMap, Strand
from cogent3.core.metadata import (
    _UNBOUND,
    MetaData,
    _info_arg_renamed,
    _warn_info_attribute,
)
from cogent3.core.profile import PSSM, MotifCountsArray, MotifFreqsArray, load_pssm
from cogent3.core.seq_storage import (
    AlignedSeqsData,
    AlignedSeqsDataABC,
    SeqsDataABC,
)
from cogent3.core.slice_record import SliceRecord
from cogent3.maths.stats.number import CategoryCounter
from cogent3.util.dict_array import DictArray, DictArrayTemplate
from cogent3.util.misc import (
    get_setting_from_environ,
    negate_condition,
)
from cogent3.util.union_dict import UnionDict

if TYPE_CHECKING:  # pragma: no cover
    from collections.abc import Callable, Iterable, Iterator
    from collections.abc import Sequence as PySeq

    from scinexus.io_util import PathType

    from cogent3.core.genetic_code import GeneticCode
    from cogent3.core.seqview import (
        AlignedDataViewABC,
        SeqViewABC,
    )
    from cogent3.core.tree import PhyloNode
    from cogent3.draw.dotplot import Dotplot
    from cogent3.draw.drawable import AnnotatedDrawable, Drawable, Shape
    from cogent3.evolve.fast_distance import DistanceMatrix
    from cogent3.maths.stats.contingency import TestResult

MolTypes = c3_moltype.MolTypeLiteral | c3_moltype.MolType[Any]
GeneticCodeTypes = Union["GeneticCode | str | int"]
NumpyIntArrayType = npt.NDArray[numpy.integer]
NumpyFloatArrayType = npt.NDArray[numpy.floating]

# number of sequences listed by the text representation of a collection. The
# num_seqs repr policy setting is not used as its default suits html display.
_REPR_NUM_SEQS = 3


def _complement_if_nucleic(
    moltype: c3_moltype.MolType[Any], seq: NumpyIntArrayType
) -> NumpyIntArrayType:
    # a reversed view of a moltype without a complement is just reversed
    return moltype.complement(seq) if moltype.is_nucleic else seq


def _require_nucleic(moltype: c3_moltype.MolType[Any]) -> None:
    if not moltype.is_nucleic:
        msg = f"moltype must be a DNA/RNA, not {moltype.name!r}"
        raise c3_moltype.MolTypeError(msg)


class Aligned(AnnotatableMixin):
    """A single sequence in an alignment.

    Notes
    -----
    This is a wrapper around a ``AlignedDataView``. This class performs any
    complementing needed. It can be cast directly to a string or numpy array,
    e.g. ``numpy.array(<aligned instance>)`` returns a numpy unsigned 8-bit
    integer array.
    """

    __slots__ = ("_annotation_db", "_data", "_moltype", "_name")

    def __init__(
        self,
        data: AlignedDataViewABC,
        moltype: c3_moltype.MolType[str],
        name: str | None = None,
        annotation_db: AnnotationDbABC | list[AnnotationDbABC] | None = None,
    ) -> None:
        self._data = data
        self._moltype = moltype
        self._name = name or data.seqid
        self._annotation_db: list[AnnotationDbABC] = (
            [] if annotation_db is None else self._init_annot_db_value(annotation_db)
        )

    @classmethod
    def from_map_and_seq(
        cls, indel_map: IndelMap, seq: c3_sequence.Sequence
    ) -> Aligned:
        """Creates an Aligned instance from an indel map and a Sequence."""
        moltype = seq.moltype
        # refactor: design   # noqa: ERA001, RUF100
        # this is a temporary approach during migration to new_types
        # to support the sequence alignment algorithms
        # a better solution is to create a AlignedDataView instance the
        # map and seq directly without requiring a parent AlignedSeqsData
        name = cast("str", seq.name)
        asd = AlignedSeqsData.from_seqs_and_gaps(
            seqs={name: numpy.array(seq)},
            gaps={name: indel_map.array},
            alphabet=moltype.most_degen_alphabet(),
        )

        return cls(asd.get_view(name), moltype)

    @classmethod
    def from_map_and_aligned_data_view(
        cls,
        indel_map: IndelMap,
        seq: AlignedDataViewABC,
    ) -> Aligned:
        """Creates an Aligned instance from an indel map and AlignedDataView."""
        moltype = cast("c3_moltype.MolType[Any]", seq.alphabet.moltype)
        seqid = cast("str", seq.seqid)
        seq_arr = seq.array_value
        # refactor: design   # noqa: ERA001, RUF100
        # see above comment in from_map_and_seq
        asd = AlignedSeqsData.from_seqs_and_gaps(
            seqs={seqid: seq_arr},
            gaps={seqid: indel_map.array},
            alphabet=moltype.most_degen_alphabet(),
        )

        return cls(asd.get_view(seqid), moltype)

    def __len__(self) -> int:
        return len(self.map)

    @property
    def data(self) -> AlignedDataViewABC:
        return self._data

    @property
    def map(self) -> IndelMap:
        return self.data.map

    @property
    def seq(self) -> c3_sequence.Sequence:
        """the ungapped sequence."""
        # if the slice record has abs(step) > 1, we cannot retain a connection
        # to the underlying aligned seq data container because the gaps are
        # not going to be modulo the step.
        seq: SeqViewABC | NumpyIntArrayType
        if self.data.slice_record.plus_step == 1:
            # to complement or not handled by the view
            seq = self.data.get_seq_view()
        elif self.data.slice_record.step > 1:
            # we have a step, but no complementing will be required
            seq = self.moltype.degap(self.data.gapped_array_value)
        else:
            # gapped_array_value gives the reverse of the plus strand
            # so we need to complement it. We do that here because with a
            # step != 1, we cannot retain a connection to the underlying
            # annotations
            seq = self.moltype.degap(self.data.gapped_array_value)
            seq = _complement_if_nucleic(self.moltype, seq)

        mt_seq = self.moltype.make_seq(seq=seq, name=self.data.seqid)
        ann_db = self._annotation_db if self.data.slice_record.plus_step == 1 else None
        mt_seq.replace_annotation_db(ann_db)
        return mt_seq

    @property
    def gapped_seq(self) -> c3_sequence.Sequence:
        """Returns Sequence object, including gaps."""
        seq = self.data.gapped_array_value
        if self.data.slice_record.step < 0:
            seq = _complement_if_nucleic(self.moltype, seq)
        return self.moltype.make_seq(seq=seq, name=self.data.seqid)

    @property
    def moltype(self) -> c3_moltype.MolType[str]:
        return self._moltype

    @property
    def name(self) -> str:
        return cast("str", self._name)

    def gap_vector(self) -> list[bool]:
        """Returns gap_vector of positions."""
        return self.gapped_seq.gap_vector()

    def make_feature(
        self, feature: FeatureDataType, alignment: Alignment
    ) -> Feature[Alignment]:
        """returns a feature, not written into annotation_db"""
        annot = self.seq.make_feature(feature)
        inverted = self.map.to_feature_map().inverse()
        return annot.remapped_to(alignment, inverted)

    def __repr__(self) -> str:
        seq = f"{str(self)[:7]}... {len(self):,}" if len(self) > 10 else str(self)
        return (
            f"Aligned(name={self.name!r}, seq={seq!r}, moltype={self.moltype.name!r})"
        )

    def __str__(self) -> str:
        return str(self.gapped_seq)

    def __array__(
        self,
        dtype: numpy.dtype[numpy.integer] | None = None,
        copy: bool | None = None,
    ) -> NumpyIntArrayType:
        return numpy.array(self.gapped_seq, dtype=dtype)

    def __bytes__(self) -> bytes:
        return bytes(self.gapped_seq)

    def __iter__(self) -> Iterator[str]:
        """Iterates over sequence one motif (e.g. char) at a time, incl. gaps"""
        yield from self.gapped_seq

    def __getitem__(self, span: int | slice | FeatureMap) -> Aligned:
        if isinstance(span, int):
            span = slice(span, span + 1)
        if isinstance(span, slice):
            return self.__class__(data=self.data[span], moltype=self.moltype)
        if isinstance(span, FeatureMap):
            # we assume the feature map is in align coordinates
            data, gaps = self.slice_with_map(span)
            seqid = cast("str", self.data.seqid)
            seqs_data = self.data.parent.from_seqs_and_gaps(
                seqs={seqid: data},
                gaps={seqid: gaps},
                alphabet=self.moltype.most_degen_alphabet(),
            )
            view = seqs_data.get_view(seqid)

            return Aligned(view, self.moltype)

        msg = f"__getitem__ not implemented for {type(span)}"
        raise NotImplementedError(msg)

    def slice_with_map(
        self, span: FeatureMap
    ) -> tuple[NumpyIntArrayType, NumpyIntArrayType]:
        start, end = span.start, span.end
        if span.useful and len(list(span.iter_spans())) == 1:
            im = self.map[start:end]
            seq_start = self.map.get_seq_index(start)
            seq_end = self.map.get_seq_index(end)
            data = self.data.array_value[seq_start:seq_end]
            # .array_value will return the data in the correct orientation
            # which means we need to complement it if the data is reversed
            data = (
                _complement_if_nucleic(self.moltype, data)
                if self.data.slice_record.is_reversed
                else data
            )
        elif not span.useful:
            im = self.map[start:end]
            data = self.data.array_value[:0]
        else:
            # multiple spans
            align_coords = span.get_coordinates()
            im = self.map.joined_segments(align_coords)
            seq_map = self.map.make_seq_feature_map(span)
            # self.seq will return the data in the correct orientation
            # and will complement it if the data is reversed
            data = numpy.array(self.seq.gapped_by_map(seq_map))

        gaps = numpy.array([im.gap_pos, im.cum_gap_lengths]).T
        return data, gaps

    def parent_coordinates(
        self, seq_coords: bool = False, apply_offset: bool = False
    ) -> tuple[str, int, int, int]:
        """returns seqid, start, stop, strand on the parent sequence

        Parameters
        ----------
        seq_coords
            if True, the coordinates for the unaligned sequence
        apply_offset
            if True and seq_coords, adds the offset stored by the collection
            holding this sequence
        """
        return self.data.parent_coords(seq_coords=seq_coords, apply_offset=apply_offset)

    @extend_docstring_from(c3_sequence.Sequence.annotate_matches_to)
    def annotate_matches_to(
        self,
        pattern: str,
        biotype: str,
        name: str,
        allow_multiple: bool = False,
    ) -> list[Feature[c3_sequence.Sequence]]:
        return self.seq.annotate_matches_to(
            pattern=pattern,
            biotype=biotype,
            name=name,
            allow_multiple=allow_multiple,
        )


TSequenceOrAligned = TypeVar("TSequenceOrAligned", c3_sequence.Sequence, Aligned)


def _owned_metadata(
    value: Mapping[str, Any] | None, stored: Mapping[str, Any]
) -> MetaData | None:
    """Return the metadata owned by a collection whose storage holds stored."""
    if value is None:
        return None
    if not isinstance(value, MetaData):
        if isinstance(value, Info):
            value = info_to_metadata(value)
        return MetaData(stored=stored, local=value) if value else None
    if value._stored is _UNBOUND:
        result = copy.copy(value)
        result.bind(stored)
    elif value._stored is stored:
        result = copy.copy(value)
    else:
        result = MetaData.connected(value)
    if not result._local and (result._stored is stored or not result._stored):
        return None
    return result


def _known_source(source: Any) -> Any:
    # collections made before source moved into metadata recorded "unknown"
    return None if source == "unknown" else source


def _legacy_info_to_metadata(info: Mapping[str, Any] | None) -> dict[str, Any]:
    # an Info always held Refs, so an empty one in data it wrote carries nothing
    result = info_to_metadata(info or {})
    if result.get("Refs") == {}:
        del result["Refs"]
    return result


def _upgrade_legacy_kwargs(kwargs: dict[str, Any]) -> None:
    # pickles and rich dicts written before metadata replaced info and source
    if "info" in kwargs:
        legacy_info = _legacy_info_to_metadata(kwargs.pop("info"))
        if kwargs.get("metadata") is None:
            kwargs["metadata"] = legacy_info
    source = _known_source(kwargs.pop("source", None))
    if source:
        kwargs["metadata"] = {**(kwargs.get("metadata") or {}), "source": str(source)}


def _source_to_set(source: PathType | None, metadata: Mapping[str, Any] | None) -> Any:
    # a source in a plain mapping is stored as a string, as source= is
    if source or metadata is None or isinstance(metadata, MetaData):
        return source
    return metadata.get("source")


def _names_file(source: Any, path: pathlib.Path) -> bool:
    if not isinstance(source, str):
        return False
    source_path = pathlib.Path(source)
    # a bare file name, as the load apps record, matches by name
    if source_path.name == source:
        return source == path.name
    try:
        return source_path.expanduser().resolve() == path.resolve()
    except (OSError, RuntimeError, ValueError):
        return False


def _names_differ_from_storage(
    name_map: Mapping[str, str], storage_names: Iterable[str]
) -> bool:
    # a view matches its storage only if it selects every stored sequence,
    # in stored order, under its stored name
    return tuple(name_map.items()) != tuple((n, n) for n in storage_names)


class CollectionBase(AnnotatableMixin, ABC, Generic[TSequenceOrAligned]):
    @_info_arg_renamed
    def __init__(
        self,
        *,
        seqs_data: SeqsDataABC | AlignedSeqsDataABC,
        moltype: c3_moltype.MolType[Any],
        metadata: Mapping[str, Any] | None = None,
        annotation_db: AnnotationDbABC | list[AnnotationDbABC] | None = None,
        name_map: Mapping[str, str] | None = None,
        is_reversed: bool = False,
    ) -> None:
        """
        Parameters
        ----------
        seqs_data
            a SeqsDataABC or AlignedSeqsDataABC instance containg the sequence data
        moltype
            the molecular type of the sequences
        metadata
            values for the collection's metadata, which are copied
        annotation_db
            a database of annotations for the sequences
        name_map
            map between the names specified in the collection and names used in
            the underlying seqs_data. Used for when the names have been changed,
            but we want to query for annotations using the original names.
        is_reversed
            entire collection is reverse complemented
        """
        self._seqs_data = seqs_data
        self.moltype = moltype
        name_map = name_map or {name: name for name in seqs_data.names}
        self._name_map = types.MappingProxyType(name_map)
        self._is_reversed = is_reversed
        self._repr_policy: dict[str, Any] = {
            "num_seqs": 10,
            "num_pos": 60,
            "ref_name": "longest",
            "wrap": 60,
        }
        self._annotation_db: list[AnnotationDbABC] = self._init_annot_db_value(
            annotation_db
        )
        self._metadata = _owned_metadata(metadata, seqs_data.metadata)
        self._seqs: _IndexableSeqs[TSequenceOrAligned]
        self._post_init()

    @abstractmethod
    def _post_init(self) -> None: ...

    @abstractmethod
    def _get_init_kwargs(self) -> dict[str, Any]: ...

    @abstractmethod
    def __repr__(self) -> str: ...

    def _get_repr_settings(self) -> dict[str, Any]:
        settings = self._repr_policy.copy()
        settings.update(
            get_setting_from_environ(
                "COGENT3_ALIGNMENT_REPR_POLICY",
                {"num_seqs": int, "num_pos": int, "wrap": int, "ref_name": str},
            )
        )
        return settings

    def _repr_seqs_str(self) -> str:
        """comma delimited name[seq] elements for the text representation"""
        num_pos = self._get_repr_settings()["num_pos"]
        elements: list[str] = []
        for name in self.names[:_REPR_NUM_SEQS]:
            seq = str(self.seqs[name])
            seq = f"{seq[:num_pos]}..." if len(seq) > num_pos else seq
            elements.append(f"{name}[{seq}]")

        if len(self.names) > _REPR_NUM_SEQS:
            elements.append("...")

        return ", ".join(elements)

    def set_repr_policy(
        self,
        num_seqs: int | None = None,
        num_pos: int | None = None,
        ref_name: str | None = None,
        wrap: int | None = None,
    ) -> None:
        """specify policy for repr(self)

        Parameters
        ----------
        num_seqs
            number of sequences to include in the html display.
        num_pos
            length of sequences to include in represented display.
        ref_name
            name of sequence to be placed first, or "longest" (default).
            If latter, indicates longest sequence will be chosen.
        wrap
            number of printed bases per row

        Notes
        -----
        The text representation uses num_pos only, always listing at most
        3 sequences. The policy is left unchanged if any argument is invalid.
        """
        updates: dict[str, Any] = {}
        if num_seqs is not None:
            c3_sequence.validate_positive_int("num_seqs", num_seqs)
            updates["num_seqs"] = num_seqs

        if num_pos is not None:
            c3_sequence.validate_positive_int("num_pos", num_pos)
            updates["num_pos"] = num_pos

        if ref_name is not None:
            if not isinstance(ref_name, str):
                msg = "ref_name is not a string"
                raise TypeError(msg)

            if ref_name != "longest" and ref_name not in self.names:
                msg = f"no sequence name matching {ref_name}"
                raise ValueError(msg)

            updates["ref_name"] = ref_name

        if wrap is not None:
            c3_sequence.validate_positive_int("wrap", wrap)
            updates["wrap"] = wrap

        self._repr_policy.update(updates)

    @property
    def metadata(self) -> MetaData:
        """The collection's metadata, a mutable mapping.

        Values held by the storage are read through it. Changes apply to
        this collection only, never to its storage.
        """
        if self._metadata is None:
            self._metadata = MetaData(stored=self._seqs_data.metadata)
        return self._metadata

    @property
    def info(self) -> MetaData:
        """Deprecated alias of metadata."""
        _warn_info_attribute()
        return self.metadata

    @info.setter
    def info(self, value: Mapping[str, Any] | None) -> None:
        _warn_info_attribute()
        metadata = self.metadata
        if value is metadata:
            return
        if isinstance(value, Info):
            value = info_to_metadata(value)
        new = value.to_dict() if isinstance(value, MetaData) else value or {}
        metadata.clear()
        metadata |= new

    @property
    def source(self) -> Any:
        """Where the data came from, ``metadata["source"]``, or None if absent.

        Setting None removes it.
        """
        if self._metadata is None:
            return self._seqs_data.metadata.get("source")
        return self._metadata.get("source")

    @source.setter
    def source(self, value: PathType | None) -> None:
        if value is None:
            self.metadata.pop("source", None)
        else:
            self.metadata["source"] = str(value)

    def metadata_to_save(self) -> dict[str, Any]:
        """Return the metadata that writing this collection saves.

        This is ``metadata.to_dict()``, except when the collection is an
        unchanged copy of its storage and its source names the storage's
        file. Then the saved source is the one that file records, or the
        file itself if it records none, so the source always names the
        original data. A path-like source is saved as a string.
        """
        # reads the storage without building self._metadata
        metadata = self._metadata
        if metadata is None:
            metadata = MetaData(stored=self._seqs_data.metadata)
        result = metadata.to_dict()
        if isinstance(source := result.get("source"), os.PathLike):
            result["source"] = os.fsdecode(source)
        path = self._seqs_data.path
        if path is None or self.modified or not _names_file(result.get("source"), path):
            return result
        result["source"] = self._seqs_data.metadata.get("source") or str(path)
        return result

    def __getstate__(self) -> dict[str, Any]:
        return self._get_init_kwargs()

    def __setstate__(self, state: dict[str, Any]) -> None:
        state["name_map"] = types.MappingProxyType(state.pop("name_map"))
        _upgrade_legacy_kwargs(state)
        obj = self.__class__(**state)

        self.__dict__.update(obj.__dict__)

    def __str__(self) -> str:
        """Returns self in FASTA-format, respecting name order."""
        from cogent3.format.sequence import FORMATTERS

        return FORMATTERS["fasta"](self.to_dict())

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, self.__class__):
            return False
        self_init = self._get_init_kwargs()
        other_init = other._get_init_kwargs()
        for key, self_val in self_init.items():
            if key in ("annotation_db", "metadata", "slice_record"):
                continue
            other_val = other_init.get(key)
            if self_val != other_val:
                return False
        return True

    def __ne__(self, other: object) -> bool:
        return not self == other

    def __del__(self):
        if getattr(self, "_annotation_db", None):
            self._annotation_db = None

    @property
    @abstractmethod
    def modified(self) -> bool: ...

    @property
    def storage(self) -> SeqsDataABC:
        """the unaligned sequence storage instance of the collection"""
        return self._seqs_data

    @storage.setter
    def storage(self, value: object) -> None:
        # storage cannot be set after initialisation
        msg = "storage cannot be set after initialisation"
        raise TypeError(msg)

    @property
    def name_map(self) -> types.MappingProxyType[str, str]:
        """returns mapping of seq names to parent seq names

        Notes
        -----
        The underlying SeqsData may have different names for the same
        sequences. This object maps the names of sequences in self to
        the names of sequences in SeqsData.
        MappingProxyType is an immutable mapping, so it cannot be
        changed. Use self.renamed_seqs() to do that.
        """
        return self._name_map

    @name_map.setter
    def name_map(self, value: dict[str, str] | None) -> None:
        """name_map can only be set at initialisation"""
        msg = "name_map cannot be set after initialisation"
        raise TypeError(msg)

    @property
    def names(self) -> tuple[str, ...]:
        """returns the names of the sequences in the collection"""
        return tuple(self._name_map.keys())

    @property
    def num_seqs(self) -> int:
        """the number of sequences in the collection"""
        return len(self.names)

    @property
    def seqs(self) -> _IndexableSeqs[TSequenceOrAligned]:
        """iterable of sequences in the collection

        Notes
        -----
        Can be indexed by a sequence name or integer index.
        Cannot be sliced.

        Returns
        -------
        Instance of ``MolType`` sequence or ``Aligned`` sequence if
        self is an ``Alignment``.
        """
        return self._seqs

    @overload
    @abstractmethod
    def to_dict(self) -> dict[str, str]: ...
    @overload
    @abstractmethod
    def to_dict(self, as_array: Literal[False]) -> dict[str, str]: ...
    @overload
    @abstractmethod
    def to_dict(self, as_array: Literal[True]) -> dict[str, NumpyIntArrayType]: ...

    @abstractmethod
    def to_dict(
        self, as_array: bool = False
    ) -> dict[str, str] | dict[str, NumpyIntArrayType]: ...

    @abstractmethod
    def to_rich_dict(self) -> dict[str, Any]: ...

    @classmethod
    @abstractmethod
    def from_rich_dict(cls, data: dict[str, Any]) -> Self: ...

    @abstractmethod
    def to_html(
        self,
        name_order: PySeq[str] | None = None,
        wrap: int = 60,
        limit: int | None = None,
        colors: Mapping[str, str] | None = None,
        font_size: int = 12,
        font_family: str = "Lucida Console",
        **kwargs: str,
    ) -> str: ...

    @abstractmethod
    def degap(
        self,
        storage_backend: str | None = None,
        *,
        with_metadata: bool = True,
        **kwargs: Any,
    ) -> SequenceCollection: ...

    @abstractmethod
    def get_translation(
        self,
        gc: GeneticCodeTypes = 1,
        incomplete_ok: bool = False,
        include_stop: bool = False,
        trim_stop: bool = True,
        *,
        with_metadata: bool = True,
        **kwargs: Any,
    ) -> Self: ...

    @abstractmethod
    def trim_stop_codons(
        self,
        gc: GeneticCodeTypes = 1,
        strict: bool = False,
        *,
        with_metadata: bool = True,
        **kwargs: Any,
    ) -> Self: ...

    @abstractmethod
    def rc(self) -> Self: ...

    @abstractmethod
    def distance_matrix(
        self, calc: str = "pdist", **kwargs: bool
    ) -> DistanceMatrix: ...

    @abstractmethod
    def make_feature(
        self,
        *,
        feature: FeatureDataType,
        **kwargs: bool | None,
    ) -> Feature[Any]: ...

    @abstractmethod
    def add_feature(
        self,
        *,
        seqid: str | None = None,
        biotype: str,
        name: str,
        spans: list[tuple[int, int]],
        parent_id: str | None = None,
        strand: str | int = "+",
        **kwargs: bool | None,
    ) -> Feature[Any]: ...

    @abstractmethod
    def get_features(
        self,
        *,
        seqid: str | Iterator[str] | None = None,
        biotype: str | tuple[str, ...] | list[str] | set[str] | None = None,
        name: str | None = None,
        allow_partial: bool = False,
        limit: int | None = None,
        **kwargs: Any,
    ) -> Iterator[Feature[Any]]: ...

    @abstractmethod
    def is_ragged(self) -> bool: ...

    @abstractmethod
    def counts_per_seq(
        self,
        motif_length: int = 1,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
        exclude_unobserved: bool = False,
        warn: bool = False,
    ) -> MotifCountsArray | None: ...

    @abstractmethod
    def count_ambiguous_per_seq(self) -> DictArray: ...

    @abstractmethod
    def strand_symmetry(self, motif_length: int = 1) -> dict[str, TestResult]: ...

    def duplicated_seqs(self) -> list[list[str]]:
        """returns the names of duplicated sequences"""
        seq_hashes: defaultdict[str, list[str]] = defaultdict(list)
        for n, n2 in self.name_map.items():
            h = cast("str | None", self.storage.get_hash(n2))
            if h is None:
                cls = self.__class__.__name__
                msg = (
                    f"{cls} has an inconsistent state, no sequence found for name={n!r}"
                )
                raise RuntimeError(msg)
            seq_hashes[h].append(n)
        return [v for v in seq_hashes.values() if len(v) > 1]

    def to_json(self) -> str:
        """returns json formatted string"""
        return json.dumps(self.to_rich_dict())

    def to_fasta(self, block_size: int = 60) -> str:
        """Return collection in Fasta format.

        Parameters
        ----------
        block_size
            the sequence length to write to each line,
            by default 60

        Returns
        -------
        The collection in Fasta format.
        """
        fasta = c3_plugin.get_seq_format_writer_plugin(format_name="fasta")
        return fasta.formatted(self, block_size=block_size)

    def write(
        self,
        filename: str,
        format_name: str | None = None,
        *,
        warn_unsaved_metadata: bool = False,
        **kwargs: Any,
    ) -> None:
        """Write the sequences to a file, preserving order of sequences.

        Parameters
        ----------
        filename
            name of the sequence file
        format_name
            format of the sequence file
        warn_unsaved_metadata
            if True, emit a UserWarning when the format cannot save the
            collection's metadata

        Notes
        -----

        If format_name is None, will attempt to infer format from the filename
        suffix.
        """

        suffix, _ = get_format_suffixes(filename)
        if format_name is None and suffix:
            format_name = suffix

        if format_name == "json":
            with atomic_write(filename, mode="wt") as f:
                f.write(self.to_json())
            return

        if "order" not in kwargs:
            kwargs["order"] = self.names

        writer = c3_plugin.get_seq_format_writer_plugin(
            format_name=format_name,
            file_suffix=suffix,
            unaligned_seqs=type(self) is SequenceCollection,
        )
        if warn_unsaved_metadata:
            from cogent3.format.sequence import warn_if_metadata_unsaved

            warn_if_metadata_unsaved(self.metadata_to_save(), writer, stacklevel=3)
        _ = writer.write(seqcoll=self, path=filename, **kwargs)

    def dotplot(
        self,
        name1: str | None = None,
        name2: str | None = None,
        window: int = 20,
        threshold: int | None = None,
        k: int | None = None,
        min_gap: int = 0,
        width: int = 500,
        title: str | None = None,
        rc: bool = False,
        biotype: str | tuple[str] | None = None,
        show_progress: bool | Progress | dict[str, Any] = False,  # type: ignore[type-arg]
    ) -> Dotplot | AnnotatedDrawable:
        """make a dotplot between two sequences.

        Parameters
        ----------
        name1, name2
            names of sequences -- if not provided, a random choice is made
        window
            segment size for comparison between sequences
        threshold
            windows where the sequences are identical >= threshold are a match
        k
            size of k-mer to break sequences into. Larger values increase
            speed but reduce resolution. If not specified, and
            window == threshold, then k is set to window. Otherwise, it is
            computed as the maximum of {threshold // (window - threshold), 5}.
        min_gap
            permitted gap for joining adjacent line segments, default is no gap
            joining
        width
            figure width. Figure height is computed based on the ratio of
            len(seq1) / len(seq2)
        title
            title for the plot
        rc
            include dotplot of reverse compliment also. Only applies to Nucleic
            acids moltypes
        biotype
            if selected sequences are annotated, display only these biotypes

        Returns
        -------
        a Drawable or AnnotatedDrawable
        """
        from cogent3.draw.dotplot import Dotplot
        from cogent3.draw.drawable import AnnotatedDrawable

        randgen = numpy.random.default_rng()
        if k is not None and not (0 < k < window):
            msg = f"{k=} must be positive, < {window=} and < {threshold=}"
            raise ValueError(msg)

        if len(self.names) == 1:
            name1 = name2 = self.names[0]
        elif name1 is None and name2 is None:
            name1, name2 = cast(
                "tuple[str, str]",
                randgen.choice(self.names, size=2, replace=False).tolist(),
            )
        elif not (name1 and name2):
            names: list[str] = cast(
                "list[str]", list(set[str | None]({*self.names, None}) ^ {name1, name2})
            )
            name = cast("str", next(iter(randgen.choice(names, size=1))).item())
            name1 = name1 or name
            name2 = name2 or name

        if not {name1, name2} <= set(self.names):
            msg = f"{name1}, {name2} missing"
            raise ValueError(msg)

        seq1: c3_sequence.Sequence | Aligned = self.seqs[name1]
        seq2: c3_sequence.Sequence | Aligned = self.seqs[name2]
        if not self.has_annotation_db():
            annotated = False
        else:
            annotated = any(
                self.annotation_db.num_matches(seqid=self._name_map[n], biotype=biotype)
                for n in [name1, name2]
            )
        dotplot = Dotplot(
            seq1,
            seq2,
            isinstance(self, Alignment),
            window=window,
            threshold=threshold,
            k=k,
            min_gap=min_gap,
            xtitle=None if annotated else seq1.name,
            ytitle=None if annotated else seq2.name,
            title=title,
            moltype=self.moltype,
            rc=rc,
            show_progress=show_progress,
            width=width,
        )
        if not annotated:
            return dotplot

        if isinstance(seq1, Aligned):
            seq1 = seq1.seq
        bottom = seq1.get_drawable(biotype=biotype)
        if isinstance(seq2, Aligned):
            seq2 = seq2.seq
        left = seq2.get_drawable(biotype=biotype, vertical=True)
        return AnnotatedDrawable(
            dotplot,
            left_track=left,
            bottom_track=bottom,
            xtitle=seq1.name,
            ytitle=seq2.name,
            title=title,
            xrange=[0, len(seq1)],
            yrange=[0, len(seq2)],
        )

    def iter_seqs(
        self,
        seq_order: Iterable[str | int] | None = None,
    ) -> Iterator[TSequenceOrAligned]:
        """Iterates over sequences in the collection, in order.

        Parameters
        ----------
        seq_order:
            list of seqids giving the order in which seqs will be returned.
            Defaults to self.names
        """
        if seq_order is None:
            yield from self.seqs
        else:
            for name in seq_order:
                yield self.seqs[name]

    def take_seqs(
        self,
        names: str | PySeq[str],
        negate: bool = False,
        copy_annotations: bool = False,
        **kwargs: Any,
    ) -> Self:
        """Returns new collection containing only specified seqs.

        Parameters
        ----------
        names
            sequences to select (or exclude if negate=True)
        negate
            select all sequences EXCEPT names
        kwargs
            keyword arguments to be passed to the constructor of the new collection
        copy_annotations
            if True, only annotations from selected seqs are copied to the annotation_db
            of the new collection
        """

        # to return a new collection with a subset of the sequences we dont
        # want to modify the underlying data, instead we create a new collection
        # with a subset of the names, recorded in the name_map dict.

        # refactor: design, reimplement on Alignment. on which, if self.array_seqs
        # defined, assign result of self._array_seqs.take(subset_name_indices) to
        # resulting alignments _array_seqs attribute

        if isinstance(names, str):
            names = [names]

        if negate:
            names = [name for name in self.names if name not in names]

        if not names:
            msg = f"{names=} and {negate=} resulted in no names"
            raise ValueError(msg)

        if diff := set(names) - set(self.names):
            msg = f"The following provided names not found in collection: {diff}"
            raise ValueError(msg)

        selected_name_map = {name: self._name_map[name] for name in names}

        init_kwargs = self._get_init_kwargs()
        init_kwargs["name_map"] = selected_name_map
        if self.has_annotation_db():
            if copy_annotations:
                ann_db = type(self.annotation_db)()
                ann_db.update(
                    annot_db=cast("AnnotationDbABC", self.annotation_db),
                    seqids=list(selected_name_map.values()),
                )
            else:
                ann_db = self.annotation_db
            init_kwargs["annotation_db"] = ann_db

        return self.__class__(**init_kwargs)

    def get_seq_names_if(
        self,
        f: Callable[[TSequenceOrAligned], bool],
        negate: bool = False,
    ) -> list[str]:
        """Returns list of names of seqs where f(seq) is True.

        Parameters
        ----------
        f
            function that takes a sequence object and returns True or False
        negate
            select all sequences EXCEPT those where f(seq) is True

        Notes
        -----
        Sequence objects can be converted into strings or numpy arrays using
        str() and numpy.array() respectively.
        """
        get = self.seqs

        new_f = negate_condition(f) if negate else f

        return [name for name in self.names if new_f(get[name])]

    def take_seqs_if(
        self,
        f: Callable[[TSequenceOrAligned], bool],
        negate: bool = False,
    ) -> Self:
        """Returns new collection containing seqs where f(seq) is True.

        Parameters
        ----------
        f
            function that takes a sequence object and returns True or False
        negate
            select all sequences EXCEPT those where f(seq) is True

        Notes
        -----
        Sequence objects can be converted into strings or numpy arrays using
        str() and numpy.array() respectively.
        """
        return self.take_seqs(self.get_seq_names_if(f, negate))

    def get_seq(
        self,
        seqname: str,
        copy_annotations: bool = False,
    ) -> c3_sequence.Sequence:
        """Return a Sequence object for the specified seqname.

        Parameters
        ----------
        seqname
            name of the sequence to return
        copy_annotations
            if True, only the annotations for the specified sequence are copied
            to the annotation database of the Sequence object which is decoupled
            from this collection. If False, the connection to this collections db
            is retained.
        """
        seq: c3_sequence.Sequence | Aligned = self.seqs[seqname]
        if isinstance(seq, Aligned):
            seq = seq.seq
        if copy_annotations and self.has_annotation_db():
            db = type(self.annotation_db)()
            db.update(
                annot_db=cast("AnnotationDbABC", self.annotation_db),
                seqids=seq._require_resolved_seqid(),
            )
            # seq shares the collection's db, replacing it in place would close it
            return seq._copy_view(annotation_db=db)

        seq.replace_annotation_db(self._annotation_db, check=False)

        return seq

    def add_seqs(
        self,
        seqs: Mapping[str, str | bytes | NumpyIntArrayType],
        *,
        force_unique_keys: bool = True,
        with_metadata: bool = True,
        as_displayed: bool = True,
    ) -> Self:
        """Returns new collection with additional sequences.

        Parameters
        ----------
        seqs
            {name: sequence, ...} where a name is a str and a sequence is a
            str, bytes or a numpy array of alphabet indices with the
            collection's dtype
        force_unique_keys
            if True, raises ValueError if any name already exists in the
            collection or its storage. If False, existing sequences with
            those names are overwritten.
        with_metadata
            if False, the result has no metadata
        as_displayed
            only affects a reversed collection. If True, the new sequences
            read as given, in the orientation of the existing ones. If False,
            they are stored as given and so read reversed (reverse
            complemented for DNA and RNA).

        Raises
        ------
        TypeError
            if seqs is not a mapping, a name is not a str, a sequence is not
            a str, bytes or numpy array, or an array's dtype differs from the
            collection's
        ValueError
            if a name already exists and force_unique_keys is True, an array
            is not 1-dimensional, the collection is a sliced alignment, or
            the sequences are not the same length as an alignment
        AlphabetError
            if a sequence contains characters or indices invalid for the
            collection's alphabet
        """
        if not isinstance(seqs, Mapping):
            msg = (
                "seqs must be a mapping of name to sequence, "
                f"not {type(seqs).__name__!r}"
            )
            raise TypeError(msg)

        if force_unique_keys and not self._name_map.keys().isdisjoint(seqs):
            msg = "One or more sequence names already exist in collection"
            raise ValueError(msg)

        dtype = numpy.dtype(self._seqs_data.alphabet.dtype)
        flip = as_displayed and self._displays_reversed
        data: dict[str, bytes | NumpyIntArrayType] = {}
        for name, seq in seqs.items():
            if not isinstance(name, str):
                msg = (
                    f"sequence name {name!r} must be a str, not {type(name).__name__!r}"
                )
                raise TypeError(msg)
            if not isinstance(seq, (str, bytes, numpy.ndarray)):
                msg = (
                    f"sequence {name!r} must be a str, bytes or numpy array, "
                    f"not {type(seq).__name__!r}"
                )
                raise TypeError(msg)
            if isinstance(seq, numpy.ndarray) and seq.dtype != dtype:
                msg = (
                    f"array for sequence {name!r} has dtype {seq.dtype}, "
                    f"collection dtype is {dtype}"
                )
                raise TypeError(msg)
            if isinstance(seq, numpy.ndarray) and seq.ndim != 1:
                msg = f"array for sequence {name!r} must be 1-dimensional"
                raise ValueError(msg)
            raw = coerce_to_raw_seq_data(seq, self.moltype).seq
            if flip:
                raw = self.moltype.rc(raw) if self.moltype.is_nucleic else raw[::-1]
            data[name] = raw

        seqs_data = self._seqs_data.add_seqs(data, force_unique_keys=force_unique_keys)
        init_kwargs = self._get_init_kwargs()
        init_kwargs |= {
            "seqs_data": seqs_data,
            "name_map": {**self._name_map, **{name: name for name in data}},
            "metadata": self._metadata_for(with_metadata, seqs_data),
        }
        return self.__class__(**init_kwargs)

    @property
    def _displays_reversed(self) -> bool:
        return self._is_reversed

    def renamed_seqs(self, renamer: Callable[[str], str]) -> Self:
        """Returns new collection with renamed sequences.

        Parameters
        ----------
        renamer
            callable that takes a name string and returns a string

        Raises
        ------
        ValueError if renamer produces duplicate names.

        Notes
        -----
        The resulting object stores the mapping of new to old names in
        self.name_map.
        """
        new_name_map: dict[str, str] = {}
        for name, parent_name in self._name_map.items():
            new_name = renamer(name)
            # we retain the parent_name when it differs from the name,
            # this can happen after multiple renames on the same collection
            parent_name = parent_name if name != parent_name else name
            new_name_map[new_name] = parent_name

        if len(new_name_map) != len(self._name_map):
            msg = f"non-unique names produced by {renamer=}"
            raise ValueError(msg)

        init_args = self._get_init_kwargs()
        init_args["name_map"] = new_name_map

        return self.__class__(**init_args)

    def _metadata_for(
        self,
        with_metadata: bool,
        seqs_data: SeqsDataABC | AlignedSeqsDataABC | None,
    ) -> MetaData | None:
        # the metadata argument for a result whose storage is seqs_data, which
        # is None when that storage is built elsewhere and so holds no metadata
        if with_metadata:
            if self._metadata is not None or seqs_data is self._seqs_data:
                return self._metadata
            # the constructor connects this to the new storage, or reduces it
            # to None when the result reads the same storage
            stored = self._seqs_data.metadata
            return MetaData(stored=stored) if stored else None
        if seqs_data is None:
            return None
        # the result can read storage holding metadata, so every key is hidden
        hidden = MetaData(stored=seqs_data.metadata)
        hidden.clear()
        return hidden

    def _unchanged(self, with_metadata: bool = True) -> Self:
        # a new view rather than self, so editing the result's metadata
        # never reaches self
        kwargs = self._get_init_kwargs()
        kwargs["metadata"] = self._metadata_for(with_metadata, self._seqs_data)
        return self.__class__(**kwargs)

    def to_moltype(self, moltype: MolTypes, *, with_metadata: bool = True) -> Self:
        """returns copy of self with changed moltype

        Parameters
        ----------
        moltype
            name of the new moltype, e.g, 'dna', 'rna'.
        with_metadata
            if False, the result has no metadata

        Notes
        -----
        Cannot convert from nucleic acids to proteins. Use get_translation() for that.

        """
        mtype = c3_moltype.get_moltype(moltype)
        if mtype is self.moltype:
            return self._unchanged(with_metadata)

        alpha = mtype.most_degen_alphabet()
        try:
            new_seqs_data = self._seqs_data.to_alphabet(alpha)
        except c3_moltype.MolTypeError as e:
            msg = f"Failed to convert moltype from {self.moltype.label} to {moltype}"
            raise c3_moltype.MolTypeError(
                msg,
            ) from e

        init_kwargs = self._get_init_kwargs()
        init_kwargs["seqs_data"] = new_seqs_data
        init_kwargs["moltype"] = mtype
        init_kwargs["metadata"] = self._metadata_for(with_metadata, new_seqs_data)

        return self.__class__(**init_kwargs)

    def to_dna(self, *, with_metadata: bool = True) -> Self:
        """returns copy of self as a collection of DNA moltype seqs"""
        return self.to_moltype("dna", with_metadata=with_metadata)

    def to_rna(self, *, with_metadata: bool = True) -> Self:
        """returns copy of self as a collection of RNA moltype seqs"""
        return self.to_moltype("rna", with_metadata=with_metadata)

    def has_terminal_stop(self, gc: GeneticCodeTypes = 1, strict: bool = False) -> bool:
        """Returns True if any sequence has a terminal stop codon.

        Parameters
        ----------
        gc
            valid input to cogent3.get_code(), a genetic code object, number
            or name
        strict
            If True, raises an exception if a seq length not divisible by 3
        """
        for seq_name in self.names:
            seq: c3_sequence.Sequence | Aligned = self.seqs[seq_name]
            if isinstance(seq, Aligned):
                seq = seq.seq
            seq = cast("c3_sequence.NucleicAcidSequenceBase", seq)
            if seq.has_terminal_stop(gc=gc, strict=strict):
                return True
        return False

    def reverse_complement(self) -> Self:
        """Returns the reverse complement of all sequences in the collection.
        A synonym for rc.
        """
        return self.rc()

    def copy_annotations(self, seq_db: AnnotationDbABC) -> None:
        """copy annotations into attached annotation db

        Parameters
        ----------
        seq_db
            compatible annotation db

        Notes
        -----
        Only copies annotations for records with seqid in self.names
        """
        if not isinstance(seq_db, AnnotationDbABC):
            msg = f"type {type(seq_db)} does not match AnnotationDbABC interface"
            raise TypeError(
                msg,
            )

        num = 0
        for seqid in self.names:
            num += seq_db.num_matches(seqid=seqid)
            if num > 0:
                break
        else:
            # no matching ID's, nothing to do
            return

        if not self.has_annotation_db():
            self.replace_annotation_db(type(seq_db)())

        if self.annotation_db.compatible(
            cast("AnnotationDbABC", seq_db), symmetric=False
        ):
            # our db contains the tables in other, so we update in place
            self.annotation_db.update(
                annot_db=cast("AnnotationDbABC", seq_db), seqids=self.names
            )
        else:
            # we use the union method to define a new one
            # the setter handles propagation of the new instance to bound
            # sequences
            self.replace_annotation_db(
                cast(
                    "AnnotationDbABC",
                    self.annotation_db.union(cast("AnnotationDbABC", seq_db)),
                ),
                check=False,
            )

    def get_ambiguous_positions(self) -> dict[str, dict[int, str | bytes]]:
        """Returns dict of seq:{position:char} for ambiguous chars.

        Used in likelihood calculations.
        """
        result: dict[str, dict[int, str | bytes]] = {}
        alpha = self.moltype.most_degen_alphabet()
        for name in self.names:
            ambig: dict[int, str | bytes] = {}
            result[name] = ambig
            array = numpy.array(self.seqs[name])
            for i in numpy.where(array > cast("int", alpha.gap_index))[0]:
                ambig[int(i)] = alpha[array[i]]
        return result

    def counts(
        self,
        motif_length: int = 1,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
        exclude_unobserved: bool = False,
    ) -> MotifCountsArray | None:
        """counts of motifs

        Parameters
        ----------
        motif_length
            number of elements per character.
        include_ambiguity
            if True, motifs containing ambiguous characters from the seq moltype
            are included. No expansion of those is attempted.
        allow_gap
            if True, motifs containing a gap character are included.
        exclude_unobserved
            if True, unobserved motif combinations are excluded.

        Notes
        -----
        only non-overlapping motifs are counted
        """
        per_seq = self.counts_per_seq(
            motif_length=motif_length,
            include_ambiguity=include_ambiguity,
            allow_gap=allow_gap,
            exclude_unobserved=exclude_unobserved,
        )
        if per_seq is None:
            return None
        return per_seq.motif_totals()

    def get_motif_probs(
        self,
        alphabet: c3_alphabet.CharAlphabet[Any] | None = None,
        include_ambiguity: bool = False,
        exclude_unobserved: bool = False,
        allow_gap: bool = False,
        pseudocount: int = 0,
    ) -> dict[str, float]:  # refactor: using array
        """Return a dictionary of motif probs, calculated as the averaged
        frequency across sequences.

        Parameters
        ----------
        alphabet
            alphabet to use for motifs
        include_ambiguity
            if True resolved ambiguous codes are included in estimation of
            frequencies.
        exclude_unobserved
            if True, motifs that are not present in the alignment are excluded
            from the returned dictionary.
        allow_gap
            allow gap motif
        pseudocount
            value to add to each count

        Notes
        -----

        only non-overlapping motifs are counted
        """
        moltype = self.moltype
        if alphabet is None:
            alphabet = moltype.alphabet
            if allow_gap:
                alphabet = cast(
                    "c3_alphabet.CharAlphabet[Any]", moltype.gapped_alphabet
                )

        motif_len = alphabet.motif_len
        counts: Counter[str] = Counter()
        for seq_name in self.names:
            sequence: TSequenceOrAligned | list[str] = self.seqs[seq_name]
            if motif_len > 1:
                sequence = [
                    str(sequence[i : i + motif_len])
                    for i in range(0, len(sequence) + 1 - motif_len, motif_len)
                ]
            for motif in sequence:
                if not allow_gap and cast("str", self.moltype.gap) in motif:
                    continue

                counts[motif] += 1

        probs: dict[str, float] = {}
        if not exclude_unobserved:
            for motif in alphabet:
                probs[motif] = pseudocount

        count: float
        for motif, count in counts.items():
            motif_set = moltype.resolve_ambiguity(motif, alphabet=alphabet)
            if len(motif_set) > 1:
                if include_ambiguity:
                    count = float(count) / len(motif_set)
                else:
                    continue
            for motif in motif_set:
                probs[motif] = probs.get(motif, pseudocount) + count

        total = float(sum(probs.values()))
        for motif in probs:
            probs[motif] /= total

        return probs

    def probs_per_seq(
        self,
        motif_length: int = 1,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
        exclude_unobserved: bool = False,
        warn: bool = False,
    ) -> MotifFreqsArray | None:
        """return frequency array of motifs per sequence

        Parameters
        ----------
        motif_length
            number of characters per motif
        include_ambiguity
            if True, include motifs containing ambiguous characters
            from the seq moltype are included. No expansion of those is attempted.
        allow_gap
            if True, include motifs containing a gap character
        exclude_unobserved
            if True, exclude motifs not present in the sequences in
            the resulting array
        warn
            warns if motif_length > 1 and collection trimmed to produce motif
            columns.
        """

        counts = self.counts_per_seq(
            motif_length=motif_length,
            include_ambiguity=include_ambiguity,
            allow_gap=allow_gap,
            exclude_unobserved=exclude_unobserved,
            warn=warn,
        )
        return None if counts is None else counts.to_freq_array()

    def entropy_per_seq(
        self,
        motif_length: int = 1,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
        exclude_unobserved: bool = True,
        warn: bool = False,
    ) -> NumpyFloatArrayType | None:
        """Returns the Shannon entropy per sequence.

        Parameters
        ----------
        motif_length: int
            number of characters per tuple.
        include_ambiguity: bool
            if True, motifs containing ambiguous characters
            from the seq moltype are included. No expansion of those is attempted.
        allow_gap: bool
            if True, motifs containing a gap character are included.
        exclude_unobserved: bool
            if True, unobserved motif combinations are excluded.
        warn
            warns if motif_length > 1 and alignment trimmed to produce
            motif columns

        Notes
        -----
        For motif_length > 1, it's advisable to specify exclude_unobserved=True,
        this avoids unnecessary calculations.
        """
        probs = self.probs_per_seq(
            motif_length=motif_length,
            include_ambiguity=include_ambiguity,
            allow_gap=allow_gap,
            exclude_unobserved=exclude_unobserved,
            warn=warn,
        )

        return None if probs is None else probs.entropy()

    def get_lengths(
        self,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
    ) -> DictArray:
        """returns sequence lengths as a dict of {seqid: length}

        Parameters
        ----------
        include_ambiguity
            if True, motifs containing ambiguous characters
            from the seq moltype are included. No expansion of those is attempted.
        allow_gap
            if True, motifs containing a gap character are included.

        """
        msg = "get_lengths not implemented yet"
        raise NotImplementedError(msg)

    def pad_seqs(
        self, pad_length: int | None = None, *, with_metadata: bool = True
    ) -> Self:
        """Returns copy in which sequences are padded with the gap character to same length.

        Parameters
        ----------
        pad_length
            Length all sequences are to be padded to. Will pad to max sequence
            length if pad_length is None or less than max length.
        with_metadata
            if False, the result has no metadata
        """

        max_len = max(
            self._seqs_data.get_seq_length(n) for n in self._name_map.values()
        )

        if pad_length is None or pad_length < max_len:
            pad_length = max_len

        padded_seqs: dict[str, NumpyIntArrayType] = {}
        for seq in self.seqs:
            padded_seq = numpy.full(
                shape=pad_length,
                fill_value=cast(
                    "int",
                    cast(
                        "c3_alphabet.CharAlphabet[Any]", self.moltype.gapped_alphabet
                    ).gap_index,
                ),
                dtype=self.moltype.most_degen_alphabet().dtype,
            )
            padded_seq[: len(seq)] = numpy.array(seq)
            # the padded_seqs dict will be used to create the seqs_data, so the
            # keys should be the seqids from the original seqs_data, if this differs
            # from the seq name, this will be recorded in the name_map
            padded_seqs[self.name_map[cast("str", seq.name)]] = padded_seq

        init_kwargs = self._get_init_kwargs()
        # when we access .seqs, if the collection has been reversed, this will have
        # been applied to the returned Sequence, so we reset it to False for the
        # returned collection
        init_kwargs["seqs_data"] = self._seqs_data.from_seqs(
            data=padded_seqs,
            alphabet=self._seqs_data.alphabet,
            offset=self._seqs_data.offset,
        )
        init_kwargs["metadata"] = self._metadata_for(
            with_metadata, init_kwargs["seqs_data"]
        )
        init_kwargs["is_reversed"] = False
        return self.__class__(**init_kwargs)

    def get_identical_sets(
        self,
        mask_degen: bool = False,
    ) -> list[set[str]]:  # refactor: array/simplify
        """returns sets of names for sequences that are identical

        Parameters
        ----------
        mask_degen
            if True, degenerate characters are ignored

        """

        if self.is_ragged():
            msg = "not all seqs same length, cannot get identical sets"
            raise ValueError(msg)

        if mask_degen and not self.moltype.degen_alphabet:
            warnings.warn(
                "in get_identical_sets, mask_degen has no effect as moltype "
                f"{self.moltype.label!r} has no degenerate characters",
                UserWarning,
                stacklevel=2,
            )
            mask_degen = False

        def reduced(seq: str, indices: list[int]) -> str:
            return "".join(seq[i] for i in range(len(seq)) if i not in indices)

        identical_sets: list[set[str]] = []
        seen: list[str] = []

        # if strict, we do a sort and one pass through the list
        seqs = self.to_dict()
        if not mask_degen:
            seqs_names = [(s, n) for n, s in seqs.items()]
            seqs_names.sort()
            matched = None
            dupes: defaultdict[str, set[str]] = defaultdict(set)
            for i in range(len(seqs_names) - 1):
                if seqs_names[i][0] == seqs_names[i + 1][0]:
                    matched = seqs_names[i][1] if matched is None else matched
                    dupes[matched].update([seqs_names[i + 1][1], matched])
                else:
                    matched = None
            return list(dupes.values())

        mask_posns = {
            name: self.moltype.get_degenerate_positions(seq, include_gap=True)
            for name, seq in seqs.items()
        }

        for i in range(len(self.names) - 1):
            n1 = self.names[i]
            if n1 in seen:
                continue

            seq1 = seqs[n1]
            group: set[str] = set()
            for j in range(i + 1, len(self.names)):
                n2 = self.names[j]
                if n2 in seen:
                    continue

                seq2 = seqs[n2]
                pos = mask_posns[n1] + mask_posns[n2]

                if pos:
                    seq1 = reduced(seq1, pos)
                    seq2 = reduced(seq2, pos)

                if seq1 == seq2:
                    seen.append(n2)
                    group.update([n1, n2])

            if group:
                identical_sets.append(group)

        return identical_sets

    def get_similar(
        self,
        target: c3_sequence.Sequence | Aligned,
        min_similarity: float = 0.0,
        max_similarity: float = 1.0,
        metric: Callable[
            [c3_sequence.Sequence | Aligned, c3_sequence.Sequence | Aligned],
            float,
        ] = cast(  # noqa: B008
            "Callable[[Any, Any], float]",
            c3_sequence.frac_same,
        ),
        transform: Callable[
            [c3_sequence.Sequence | Aligned], c3_sequence.Sequence | Aligned
        ]
        | None = None,
    ) -> Self:
        """Returns new SequenceCollection containing sequences similar to target.

        Parameters
        ----------
        target
            sequence object to compare to. Can be in the collection.
        min_similarity
            minimum similarity that will be kept. Default 0.0.
        max_similarity
            maximum similarity that will be kept. Default 1.0.
        metric
            a similarity function to use. Must be f(first_seq, second_seq).
            The default metric is fraction similarity, ranging from 0.0 (0%
            identical) to 1.0 (100% identical). The Sequence class have lots
            of methods that can be passed in as unbound methods to act as the
            metric, e.g. frac_same_gaps.
        transform
            transformation function to use on the sequences before the metric
            is calculated. If None, uses the whole sequences in each case. A
            frequent transformation is a function that returns a specified range
            of a sequence, e.g. eliminating the ends. Note that the transform
            applies to both the real sequence and the target sequence.

        Notes
        -----
        both min_similarity and max_similarity are inclusive.

        Warnings
        --------
        if the transformation changes the type of the sequence (e.g. extracting
        a string from an RnaSequence object), distance metrics that depend on
        instance data of the original class may fail.
        """
        if transform:
            target = transform(target)

        def m(x: c3_sequence.Sequence | Aligned) -> float:
            return metric(target, x)

        if transform:

            def f(x: c3_sequence.Sequence | Aligned) -> bool:
                result = m(transform(x))
                return min_similarity <= result <= max_similarity

        else:

            def f(x: c3_sequence.Sequence | Aligned) -> bool:  # type: ignore[misc]
                result = m(x)
                return min_similarity <= result <= max_similarity

        return self.take_seqs_if(f)

    def drop_duplicated_seqs(self) -> Self:
        """returns a copy of self without duplicated sequences

        Notes
        -----
        Retains the first sequence of each duplicte group.
        """
        dupes = self.duplicated_seqs()
        if not dupes:
            return self._unchanged()

        omit: list[str] = []
        for group in dupes:
            omit.extend(group[1:])
        return self.take_seqs(omit, negate=True)

    def has_annotation_db(self) -> bool:
        """returns True if self has annotation db"""
        return bool(self._annotation_db)


class SequenceCollection(CollectionBase[c3_sequence.Sequence]):
    """A container of unaligned sequences.

    Notes
    -----
    Should be constructed using ``make_unaligned_seqs()``.
    """

    @_info_arg_renamed
    def __init__(
        self,
        *,
        seqs_data: SeqsDataABC,
        moltype: c3_moltype.MolType[Any],
        metadata: Mapping[str, Any] | None = None,
        annotation_db: AnnotationDbABC | list[AnnotationDbABC] | None = None,
        name_map: Mapping[str, str] | None = None,
        is_reversed: bool = False,
    ) -> None:
        """
        Parameters
        ----------
        seqs_data
            a SeqsDataABC or AlignedSeqsDataABC instance containg the sequence data
        moltype
            the molecular type of the sequences
        metadata
            values for the collection's metadata, which are copied
        annotation_db
            a database of annotations for the sequences
        name_map
            map between the names specified in the collection and names used in
            the underlying seqs_data. Used for when the names have been changed,
            but we want to query for annotations using the original names.
        is_reversed
            entire collection is reverse complemented
        """
        self._seqs_data: SeqsDataABC
        super().__init__(
            seqs_data=seqs_data,
            moltype=moltype,
            metadata=metadata,
            annotation_db=annotation_db,
            name_map=name_map,
            is_reversed=is_reversed,
        )

    def _post_init(self) -> None:
        self._seqs: _IndexableSeqs[c3_sequence.Sequence] = _IndexableSeqs(
            self, make_seq=self._make_seq
        )

    def _get_init_kwargs(self) -> dict[str, Any]:
        """dict of all the arguments needed to initialise a new instance"""
        # both SequenceCollection and Alignment implement _get_init_kwargs,
        # ensuring methods in SequenceCollection that are inherited by Alignment
        # capture initialisation arguments unique to the subclass.
        # mutable arguments are copied
        return {
            "seqs_data": self._seqs_data,
            "moltype": self.moltype,
            "name_map": dict(self._name_map),
            "metadata": self._metadata,
            "annotation_db": self._annotation_db,
            "is_reversed": self._is_reversed,
        }

    def _make_seq(self, name: str) -> c3_sequence.Sequence:
        # seqview is given the name of the parent (if different from the current name)
        # the sequence is given the current name
        seqid = self._name_map.get(name, name)
        sv = self._seqs_data.get_view(seqid)
        if self._is_reversed:
            sv = sv[::-1]
        seq = self.moltype.make_seq(
            seq=sv,
            name=name,
            annotation_db=self._annotation_db,
        )
        seq.set_repr_policy(
            num_pos=self._repr_policy["num_pos"],
            wrap=self._repr_policy["wrap"],
        )
        return seq

    def __repr__(self) -> str:
        seqs_str = self._repr_seqs_str()
        return f"{len(self.names)}x {self.moltype.label} seqcollection: ({seqs_str})"

    def _repr_html_(self) -> str:
        settings = self._get_repr_settings()
        return self.to_html(
            name_order=self.names[: settings["num_seqs"]],
            limit=settings["num_pos"],
            wrap=settings["wrap"],
        )

    @property
    def modified(self) -> bool:
        """collection is a modification of underlying storage"""
        return self._is_reversed or _names_differ_from_storage(
            self.name_map, self.storage.names
        )

    @overload
    def to_dict(self) -> dict[str, str]: ...
    @overload
    def to_dict(self, as_array: Literal[False]) -> dict[str, str]: ...
    @overload
    def to_dict(self, as_array: Literal[True]) -> dict[str, NumpyIntArrayType]: ...

    def to_dict(
        self, as_array: bool = False
    ) -> dict[str, str] | dict[str, NumpyIntArrayType]:
        """Return a dictionary of sequences.

        Parameters
        ----------
        as_array
            if True, sequences are returned as numpy arrays, otherwise as strings
        """

        if as_array:
            return {cast("str", s.name): numpy.array(s) for s in self.seqs}
        return {cast("str", s.name): str(s) for s in self.seqs}

    def to_rich_dict(self) -> dict[str, Any]:
        """returns a json serialisable dict

        Notes
        -----
        Deserialisation the object produced by this method will not include the
        annotation_db if present.
        """
        kwargs = self._get_init_kwargs()
        kwargs.pop("is_reversed", None)  # reversal is realised
        kwargs["moltype"] = self.moltype.label
        kwargs["metadata"] = self.metadata_to_save()
        kwargs.pop("annotation_db", None)
        kwargs.pop(
            "offset",
            None,
        )  # no need for offset if we dont have an annotation_db
        kwargs.pop("seqs_data", None)  # we serialise the seqs_data directly

        data: dict[str, Any] = {
            "init_args": kwargs,
            "type": get_object_provenance(self),
            "version": __version__,
        }
        data["seqs"] = {self._name_map[cast("str", s.name)]: str(s) for s in self.seqs}

        return data

    @classmethod
    def from_rich_dict(
        cls,
        data: dict[str, Any],
    ) -> SequenceCollection:
        """returns a new instance from a rich dict"""
        init_args = dict(data["init_args"])
        _upgrade_legacy_kwargs(init_args)
        return make_unaligned_seqs(data["seqs"], **init_args)

    def degap(
        self,
        storage_backend: str | None = None,
        *,
        with_metadata: bool = True,
        **kwargs: Any,
    ) -> Self:
        """returns collection sequences without gaps or missing characters.

        Parameters
        ----------
        storage_backend
            name of the storage backend to use for the SeqsData object, defaults to
            cogent3 builtin.
        with_metadata
            if False, the result has no metadata
        kwargs
            keyword arguments for the storage driver

        Notes
        -----
        The returned collection will not retain an annotation_db if present.
        """
        if storage_backend:
            make_storage = c3_plugin.get_unaligned_storage_driver(
                storage_backend,
            ).from_seqs
        else:
            make_storage = self._seqs_data.from_seqs
        data: dict[str, NumpyIntArrayType] = {}
        for name in self.names:
            # because we are in a SequenceCollection, which cannot be sliced, so
            # we can just interrogate the bound _seqs_data directly.
            seq = self._seqs_data.get_seq_array(seqid=self._name_map.get(name, name))
            data[self.name_map[name]] = self.moltype.degap(seq)

        init_kwargs = self._get_init_kwargs()
        init_kwargs["seqs_data"] = make_storage(
            data=data,
            alphabet=self._seqs_data.alphabet,
            check=False,
            **kwargs,
        )
        init_kwargs["metadata"] = self._metadata_for(
            with_metadata, init_kwargs["seqs_data"]
        )

        return self.__class__(**init_kwargs)

    def to_html(
        self,
        name_order: PySeq[str] | None = None,
        wrap: int = 60,
        limit: int | None = None,
        colors: Mapping[str, str] | None = None,
        font_size: int = 12,
        font_family: str = "Lucida Console",
        **kwargs: str,
    ) -> str:
        """returns html with embedded styles for sequence colouring

        Parameters
        ----------
        name_order
            order of names for display.
        wrap
            number of columns per row
        limit
            truncate view of collection to this length
        colors
            {character
            moltype.
        font_size
            in points. Affects labels and sequence and line spacing
            (proportional to value)
        font_family
            string denoting font family

        Examples
        --------

        In a jupyter notebook, this code is used to provide the representation.

        .. code-block:: python

            seq_col  # is rendered by jupyter

        You can directly use the result for display in a notebook as

        .. code-block:: python

            from IPython.core.display import HTML

            HTML(seq_col.to_html())
        """
        css, styles = self.moltype.get_css_style(
            colors=colors,
            font_size=font_size,
            font_family=font_family,
        )

        seq_lengths = numpy.array(
            [self._seqs_data.get_seq_length(n) for n in self._name_map.values()],
        )
        min_val = seq_lengths.min()
        max_val = seq_lengths.max()
        med_val = numpy.median(seq_lengths)

        if name_order:
            selected = self.take_seqs(name_order)
        else:
            name_order = self.names
            selected = self

        # Stylise each character in each sequence
        gaps = "".join(
            frozenset(
                [
                    cast("str", selected.moltype.gap),
                    cast("str", selected.moltype.missing),
                ]
            )
        )
        template = '<span class="%s">%%s</span>'
        styled_seqs: defaultdict[str, list[str]] = defaultdict(list)
        max_truncated_len = 0
        for name in name_order:
            sequence = str(self.seqs[name])[:limit]
            seq_len = len(sequence)
            max_truncated_len = max(seq_len, max_truncated_len)
            start_gap = re.search(f"^[{gaps}]+", sequence)
            end_gap = re.search(f"[{gaps}]+$", sequence)
            start = 0 if start_gap is None else start_gap.end()
            end = seq_len if end_gap is None else end_gap.start()

            seq: list[str] = []
            for i, char in enumerate(sequence):
                if i < start or i >= end:
                    style = f"terminal_ambig_{self.moltype.label}"
                else:
                    style = styles[char]
                s = template % style
                s = s % char
                seq.append(s)

            styled_seqs[name] = seq

        # Ensure all sublists are of same length
        for name in styled_seqs:
            if len(styled_seqs[name]) < max_truncated_len:
                styled_seqs[name].extend(
                    [""] * (max_truncated_len - len(styled_seqs[name])),
                )

        # Make html table
        seqs = numpy.array([styled_seqs[n] for n in name_order], dtype="O")
        table = ["<table>"]
        seq_ = "<td>%s</td>"
        label_ = '<td class="label">%s</td>'
        num_row_ = '<tr class="num_row"><td></td><td><b>{:,d}</b></td></tr>'
        for i in range(0, max_truncated_len, wrap):
            table.append(num_row_.format(i))
            seqblock = seqs[:, i : i + wrap].tolist()
            for n, s in zip(name_order, seqblock, strict=False):
                s = "".join(s)
                # Filter out rows that are empty (due to combination of shorter sequences + wrapping)
                if s != "":
                    row = "".join([label_ % n, seq_ % s])
                    table.append(f"<tr>{row}</tr>")
        table.append("</table>")
        if (limit and limit < len(selected.names)) or (
            name_order and len(name_order) < len(selected.names)
        ):
            summary = f"{self.num_seqs} x {{min={min_val}, median={med_val}, max={max_val}}} (truncated to {len(name_order) if name_order else selected.num_seqs} x {limit}) {selected.moltype.label} sequence collection"  # type: ignore[arg-type]
        else:
            summary = f"{self.num_seqs} x {{min={min_val}, median={med_val}, max={max_val}}} {selected.moltype.label} sequence collection"

        text = [
            "<style>",
            ".c3align table {margin: 10px 0;}",
            ".c3align td { border: none !important; text-align: left !important; }",
            ".c3align tr:not(.num_row) td span {margin: 0 2px;}",
            ".c3align tr:nth-child(even) {background: #f7f7f7;}",
            ".c3align .num_row {background-color:rgba(161, 195, 209, 0.5) !important; border-top: solid 1px black; }",
            ".c3align .label { font-size: %dpt ; text-align: right !important; "
            "color: black !important; padding: 0 4px; display: table-cell !important; "
            "font-weight: normal !important; }" % font_size,
            "\n".join([".c3align " + style for style in css]),
            "</style>",
            '<div class="c3align">',
            "\n".join(table),
            f"<p><i>{summary}</i></p>",
            "</div>",
        ]
        return "\n".join(text)

    def get_translation(
        self,
        gc: GeneticCodeTypes = 1,
        incomplete_ok: bool = False,
        include_stop: bool = False,
        trim_stop: bool = True,
        *,
        with_metadata: bool = True,
        **kwargs: Any,
    ) -> Self:
        """translate sequences from nucleic acid to protein

        Parameters
        ----------
        gc
            genetic code, either the number or name
            (use cogent3.core.genetic_code.available_codes)
        incomplete_ok
            codons that are mixes of nucleotide and gaps converted to '?'.
            raises a ValueError if False
        include_stop
            whether to allow a stops in the translated sequence
        trim_stop
            exclude terminal stop codons if they exist
        with_metadata
            if False, the result has no metadata
        kwargs
            related to construction of the resulting object

        Returns
        -------
        A new instance of self translated into protein

        Notes
        -----
        Translating will break the relationship to an annotation_db if present.
        """
        if not self.moltype.is_nucleic:
            msg = f"moltype must be a DNA/RNA, not {self.moltype.name!r}"
            raise c3_moltype.MolTypeError(
                msg,
            )

        translated: dict[str, NumpyIntArrayType] = {}
        for seq in self.seqs:
            seq = cast("c3_sequence.NucleicAcidSequenceBase", seq)
            pep = seq.get_translation(
                gc,
                incomplete_ok=incomplete_ok,
                include_stop=include_stop,
                trim_stop=trim_stop,
            )
            translated[self.name_map[cast("str", seq.name)]] = numpy.array(pep)

        pep_moltype = c3_moltype.get_moltype(
            "protein_with_stop" if include_stop else "protein",
        )
        seqs_data = self._seqs_data.from_seqs(
            data=translated,
            alphabet=pep_moltype.most_degen_alphabet(),
        )
        return self.__class__(
            seqs_data=seqs_data,
            moltype=pep_moltype,
            name_map=self._name_map,
            metadata=self._metadata_for(with_metadata, seqs_data),
            **kwargs,
        )

    def trim_stop_codons(
        self,
        gc: GeneticCodeTypes = 1,
        strict: bool = False,
        *,
        with_metadata: bool = True,
        **kwargs: Any,
    ) -> Self:
        """Removes any terminal stop codons from the sequences

        Parameters
        ----------
        gc
            valid input to cogent3.get_code(), a genetic code object, number
            or name, defaults to standard code
        strict
            If True, raises an exception if a seq length not divisible by 3
        with_metadata
            if False, the result has no metadata
        """
        if not self.has_terminal_stop(gc=gc, strict=strict):
            return self._unchanged(with_metadata)

        new_seqs = {
            self.name_map[cast("str", s.name)]: s.trim_stop_codon(
                gc=gc, strict=strict
            ).to_array(
                apply_transforms=False,
            )
            for s in cast("Iterable[c3_sequence.NucleicAcidSequenceBase]", self.seqs)
        }

        init_kwargs = self._get_init_kwargs()
        init_kwargs["seqs_data"] = self._seqs_data.from_seqs(
            data=new_seqs,
            alphabet=self._seqs_data.alphabet,
            offset=self._seqs_data.offset,
            check=False,
        )
        init_kwargs["metadata"] = self._metadata_for(
            with_metadata, init_kwargs["seqs_data"]
        )
        init_kwargs["annotation_db"] = self._annotation_db
        return self.__class__(**init_kwargs)

    def rc(self) -> Self:
        """Returns the reverse complement of all sequences in the collection.
        A synonym for reverse_complement.

        Raises MolTypeError if the moltype is not DNA or RNA.
        """
        _require_nucleic(self.moltype)
        init_kwargs = self._get_init_kwargs()
        init_kwargs["is_reversed"] = not self._is_reversed
        return self.__class__(**init_kwargs)

    def apply_pssm(
        self,
        pssm: PSSM | None = None,
        path: str | None = None,
        background: NumpyFloatArrayType | None = None,
        pseudocount: int = 0,
        names: list[str] | str | None = None,
        show_progress: bool | Progress | dict[str, Any] = False,  # type: ignore[type-arg]
    ) -> NumpyFloatArrayType:
        """scores sequences using the specified pssm

        Parameters
        ----------
        pssm :
            A profile.PSSM instance, if not provided, will be loaded from path
        path
            path to either a jaspar or cisbp matrix (path must end have a suffix
            matching the format).
        background
            background frequencies distribution
        pseudocount
            adjustment for zero in matrix
        names
            returns only scores for these sequences and in the name order
        show_progress
            whether to display a progress bar

        Returns
        -------
        numpy array of log2 based scores at every position
        """
        assert not self.is_ragged(), "all sequences must have same length"
        assert pssm or path, "Must specify a PSSM or a path"
        assert not (pssm and path), "Can only specify one of pssm, path"

        if isinstance(names, str):
            names = [names]

        if path:
            pssm = load_pssm(path, background=background, pseudocount=pseudocount)

        pssm = cast("PSSM", pssm)
        assert set(pssm.motifs) == set(self.moltype)

        seqs = [self.seqs[n] for n in names] if names else self.seqs
        progress = (
            get_progress(show_progress=True, **show_progress)
            if isinstance(show_progress, dict)
            else get_progress(show_progress)
        )
        result = [pssm.score_seq(seq) for seq in progress(seqs, msg="Scoring")]

        return numpy.array(result)

    def distance_matrix(self, calc: str = "pdist", **kwargs: bool) -> DistanceMatrix:
        """Estimated pairwise distance between sequences

        Parameters
        ----------
        calc
            The distance calculation method to use, either "pdist" or "jc69".
            - "pdist" is an approximation of the proportion sites different.
            - "jc69" is an approximation of the Jukes Cantor distance.
        kwargs
            not supported, any keyword raises TypeError.

        Returns
        -------
        DistanceMatrix
            Estimated pairwise distances between sequences in the collection

        Notes
        -----
        pdist approximates the proportion sites different from the Jaccard
        distance. Coefficients for the approximation were derived from a
        polynomial fit between Jaccard distance of kmers with k=10 and the
        proportion of sites different using mammalian 106 protein coding
        gene DNA sequence alignments.

        jc69 approximates the Jukes Cantor distance using the approximated
        proportion sites different, i.e., a transformation of the above.
        """
        from cogent3.app.dist import get_approx_dist_calc

        if kwargs:
            msg = (
                "distance_matrix() got unexpected keyword argument(s): "
                f"{', '.join(sorted(kwargs))}"
            )
            raise TypeError(msg)

        # check moltype
        if len(self.moltype.alphabet) != 4:
            msg = "only defined for DNA/RNA molecular types"
            raise NotImplementedError(msg)

        # assert we have more than one sequence in the SequenceCollection
        if self.num_seqs == 1:
            msg = (
                "Pairwise distance cannot be computed for a single sequence. "
                "Please provide at least two sequences."
            )
            raise ValueError(
                msg,
            )

        dist_calc_app = get_approx_dist_calc(
            dist=calc,
            num_states=len(self.moltype.alphabet),
        )

        return dist_calc_app(self)

    def make_feature(
        self,
        *,
        feature: FeatureDataType,
        **kwargs: bool | None,
    ) -> Feature[c3_sequence.Sequence]:
        """
        create a feature on named sequence, or on the collection itself

        Parameters
        ----------
        feature
            a dict with all the necessary data to construct a feature

        Returns
        -------
        Feature

        Notes
        -----
        To get a feature AND add it to annotation_db, use add_feature().
        """
        return self.seqs[feature["seqid"]].make_feature(feature)

    def add_feature(
        self,
        *,
        seqid: str | None = None,
        biotype: str,
        name: str,
        spans: list[tuple[int, int]],
        parent_id: str | None = None,
        strand: str | int = "+",
        **kwargs: bool | None,
    ) -> Feature[c3_sequence.Sequence]:
        """
        add feature on named sequence

        Parameters
        ----------
        seqid
            seq name to associate with
        parent_id
            name of the parent feature
        biotype
            biological type
        name
            feature name
        spans
            plus strand coordinates
        strand
            either '+' or '-'

        Returns
        -------
        Feature
        """
        if seqid and seqid not in self.names:
            msg = f"unknown {seqid=}"
            raise ValueError(msg)
        del kwargs

        feature = {k: v for k, v in locals().items() if k != "self"}
        feature["strand"] = Strand.from_value(strand).value
        # property ensures db is created
        self.annotation_db.add_feature(**feature)
        feature.pop("parent_id", None)
        return self.make_feature(feature=cast("FeatureDataType", feature))

    def get_features(
        self,
        *,
        seqid: str | Iterator[str] | None = None,
        biotype: str | tuple[str, ...] | list[str] | set[str] | None = None,
        name: str | None = None,
        allow_partial: bool = False,
        start: int | None = None,
        stop: int | None = None,
        limit: int | None = None,
        **kwargs: Any,
    ) -> Iterator[Feature[c3_sequence.Sequence]]:
        """yields Feature instances

        Parameters
        ----------
        seqid
            limit search to features on this named sequence, defaults to search all
        biotype
            biotype of the feature, e.g. CDS, gene
        name
            name of the feature
        start
            start position of the feature (not inclusive)
        stop
            stop position of the feature (inclusive)
        allow_partial
            allow features partially overlaping self
        limit
            maximum total number of features to yield across all sequences.
            If None, all matching features are returned. Must be positive.
        kwargs
            additional keyword arguments to query the annotation db

        Notes
        -----
        - When dealing with a nucleic acid moltype, the returned features will
        yield a sequence segment that is consistently oriented irrespective
        of strand of the current instance.
        - start is non-inclusive, so if allow_partial is False, only features
        strictly starting after start will be returned.
        """

        if not self.has_annotation_db():
            return None

        if limit is not None and limit <= 0:
            msg = f"limit must be positive, got {limit!r}"
            raise ValueError(msg)

        if seqid and (seqid not in self.names):
            msg = f"unknown {seqid=}"
            raise ValueError(msg)

        if seqid is None:
            # if no seqids provided, we do direct search to find the seqids
            # that match the other parameters. This matters for collections
            # with large numbers of sequences due to the overhead of creating
            # Sequence instances. We do NOT apply limit here because we need
            # to discover all candidate seqids before yielding from any of them.
            matched = {
                record["seqid"]
                for record in self.annotation_db.get_features_matching(
                    biotype=biotype,
                    name=name,
                    start=start,
                    stop=stop,
                    allow_partial=allow_partial,
                    **kwargs,
                )
            }
            seqids = sorted(matched)
        else:
            seqids = cast(
                "list[str]", [seqid] if isinstance(seqid, str) else self.names
            )

        yielded = 0
        for seqid in seqids:
            seq = self.seqs[seqid]
            remaining = None if limit is None else limit - yielded
            for feature in seq.get_features(
                biotype=biotype,
                name=name,
                start=start,
                stop=stop,
                allow_partial=allow_partial,
                limit=remaining,
                **kwargs,
            ):
                yield feature
                yielded += 1
                if limit is not None and yielded >= limit:
                    return

    def is_ragged(self) -> bool:
        """rerturns True if sequences are of different lengths"""
        return (
            len({self._seqs_data.get_seq_length(n) for n in self._name_map.values()})
            > 1
        )

    def get_lengths(
        self,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
    ) -> DictArray:
        counts = numpy.zeros(len(self.names), dtype=int)
        for idx, n in enumerate(self.names):
            seq = self.seqs[n]
            length = len(seq)
            if not allow_gap:
                length -= seq.count_gaps()
            if not include_ambiguity:
                length -= seq.count_ambiguous()
            counts[idx] = length

        return DictArray.from_array_names(counts, self.names)

    def count_kmers(
        self,
        k: int = 1,
        use_hook: str | None = None,
        **kwargs,
    ) -> NumpyIntArrayType:
        """return kmer counts for each sequence

        Parameters
        ----------
        k
            length of kmers to count
        use_hook
            name of a third-party package that implements the quick_tree
            hook. If not specified, defaults to the first available hook or
            the cogent3 quick_tree() app. To force default, set
            use_hook="cogent3".
        **kwargs
            additional arguments to pass to the hook app constructor

        Notes
        -----
        Only states in moltype.alphabet are allowed in a kmer (the canonical
        states). If using cogent3, to get the order of kmers as strings, use
        self.moltype.alphabet.get_kmer_alphabet(k). See the documentation
        for details of any third-party hooks.

        Returns
        -------
        numpy array of shape (num_seqs, num_kmers)
        0th axis is in the order of self.names, 1st axis is in the order
        of the kmer alphabet.
        """
        from cogent3._plugin import get_count_kmers_hook

        kwargs = {"k": k, **kwargs}

        app = get_count_kmers_hook(name=use_hook, **kwargs)
        if app is not None:
            # we call main method directly so errors are raised here
            return app.main(list(self.seqs))  # type: ignore[attr-defined]

        shape = (self.num_seqs, len(self.moltype.alphabet) ** k)
        result = numpy.empty(shape, dtype=int)
        for i, name in enumerate(self.names):
            # following may be made more efficient by directly reading from storage
            # but this is simpler and handles strand transformations etc
            seq = numpy.array(self.seqs[name])
            result[i, :] = c3_sequence.count_kmers(seq, len(self.moltype.alphabet), k)
        return result

    def counts_per_seq(
        self,
        motif_length: int = 1,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
        exclude_unobserved: bool = False,
        warn: bool = False,
    ) -> MotifCountsArray | None:  # refactor: using array
        """counts of motifs per sequence

        Parameters
        ----------
        motif_length
            number of characters per tuple.
        include_ambiguity
            if True, motifs containing ambiguous characters from the seq moltype
            are included. No expansion of those is attempted.
        allow_gap
            if True, motifs containing a gap character are included.
        warn
            warns if motif_length > 1 and collection trimmed to produce motif
            columns.

        Notes
        -----

        only non-overlapping motifs are counted
        """
        cat_counts: list[CategoryCounter[str | bytes]] = []
        motifs_set: set[str | bytes] = set()
        for seq in self.seqs:
            c = seq.counts(
                motif_length=motif_length,
                include_ambiguity=include_ambiguity,
                allow_gap=allow_gap,
                warn=warn,
            )
            motifs_set.update(c.keys())
            cat_counts.append(c)

        if not exclude_unobserved:
            motifs_set.update(self.moltype.alphabet.get_kmer_alphabet(motif_length))

        # use motifs from moltype if empty sequences
        motifs = sorted(motifs_set) or sorted(self.moltype)

        if not motifs:
            return None

        counts = [c.tolist(motifs) for c in cat_counts]
        return MotifCountsArray(counts, motifs, row_indices=self.names)

    def count_ambiguous_per_seq(self) -> DictArray:
        """Counts of ambiguous characters per sequence."""

        darr = DictArrayTemplate(self.names)
        counts = numpy.array(
            [self.seqs[name].count_ambiguous() for name in self.names],
            dtype=numpy.uint32,
        )

        return darr.wrap(counts)

    def strand_symmetry(self, motif_length: int = 1) -> dict[str, TestResult]:
        """returns dict of strand symmetry test results per seq"""
        return {
            cast("str", s.name): s.strand_symmetry(motif_length=motif_length)
            for s in cast("Iterable[c3_sequence.NucleicAcidSequenceBase]", self.seqs)
        }


class Alignment(CollectionBase[Aligned]):
    """A collection of aligned sequences.

    Notes
    -----
    Should be constructed using ``make_aligned_seqs()``.
    """

    @_info_arg_renamed
    def __init__(
        self,
        seqs_data: AlignedSeqsDataABC,
        slice_record: SliceRecord | None = None,
        **kwargs: Any,
    ) -> None:
        self._seqs_data: AlignedSeqsDataABC
        super().__init__(seqs_data=seqs_data, **kwargs)
        self._slice_record = (
            slice_record
            if slice_record is not None
            else SliceRecord(parent_len=self._seqs_data.align_len)
        )
        self._array_seqs: NumpyIntArrayType | None = None

    def _post_init(self) -> None:
        self._seqs: _IndexableSeqs[Aligned] = _IndexableSeqs(
            self, make_seq=self._make_aligned
        )

    def _get_init_kwargs(self) -> dict[str, Any]:
        """returns the kwargs needed to re-instantiate the object"""
        return {
            "seqs_data": self._seqs_data,
            "moltype": self.moltype,
            "name_map": dict(self._name_map),
            "metadata": self._metadata,
            "annotation_db": self._annotation_db,
            "slice_record": self._slice_record,
        }

    def _make_aligned(self, seqid: str) -> Aligned:
        adv = self._seqs_data.get_view(
            self._name_map.get(seqid, seqid),
            slice_record=self._slice_record,
        )
        aligned = Aligned(data=adv, moltype=self.moltype, name=seqid)
        aligned.replace_annotation_db(self._annotation_db, check=False)
        return aligned

    def _mapped(self, slicemap: FeatureMap) -> Self:
        seqs: dict[str, NumpyIntArrayType] = {}
        maps: dict[str, NumpyIntArrayType] = {}
        for aligned in self.seqs:
            seq, im = aligned.slice_with_map(slicemap)
            name = self.name_map[aligned.name]
            seqs[name] = seq
            maps[name] = im

        data = self._seqs_data.from_seqs_and_gaps(
            seqs=seqs,
            gaps=maps,
            alphabet=self.moltype.most_degen_alphabet(),
        )
        kwargs = self._get_init_kwargs()
        kwargs["seqs_data"] = data
        kwargs["metadata"] = self._metadata_for(True, data)
        kwargs.pop("slice_record", None)
        kwargs.pop("annotation_db", None)
        return self.__class__(**kwargs)

    def __array__(
        self,
        dtype: numpy.dtype[numpy.integer] | None = None,
        copy: bool | None = None,
    ) -> NumpyIntArrayType:
        return self.array_seqs

    def __eq__(self, other: object) -> bool:
        return (
            super().__eq__(other)
            and self._slice_record == cast("Alignment", other)._slice_record
        )

    def __len__(self) -> int:
        return len(self._slice_record)

    @overload
    def __getitem__(
        self, index: int | slice | FeatureMap | Feature[Alignment]
    ) -> Alignment: ...
    @overload
    def __getitem__(self, index: str) -> Aligned: ...

    def __getitem__(
        self, index: str | int | slice | FeatureMap | Feature[Alignment]
    ) -> Aligned | Alignment:
        if isinstance(index, str):
            return self.seqs[index]
        if isinstance(index, int):
            new_slice = self._slice_record[index]
            kwargs = self._get_init_kwargs()
            kwargs["slice_record"] = new_slice
            return self.__class__(**kwargs)

        if isinstance(index, slice):
            new_slice = self._slice_record[index]
            kwargs = self._get_init_kwargs()
            kwargs["slice_record"] = new_slice
            if new_slice.plus_step > 1:
                # we retain the annotation database only for "simple" slices
                kwargs.pop("annotation_db", None)

            return self.__class__(**kwargs)

        if isinstance(index, FeatureMap):
            return self._mapped(index)

        if isinstance(index, Feature):
            if index.parent is not self:
                msg = "This feature applied to the wrong sequence / alignment"
                raise ValueError(msg)
            return index.get_slice()

        msg = f"__getitem__ not implemented for {type(index)}"
        raise NotImplementedError(msg)

    def __repr__(self) -> str:
        seqs_str = self._repr_seqs_str()
        return f"{len(self.names)} x {len(self)} {self.moltype.label} alignment: {seqs_str}"

    def _repr_html_(self) -> str:
        settings = self._get_repr_settings()
        return self.to_html(
            name_order=self.names[: settings["num_seqs"]],
            ref_name=settings["ref_name"],
            limit=settings["num_pos"],
            wrap=settings["wrap"],
        )

    @property
    def storage(self) -> AlignedSeqsDataABC:
        """the aligned sequence storage instance of the collection"""
        return self._seqs_data

    @storage.setter
    def storage(self, value: object) -> None:
        # storage cannot be set after initialisation
        msg = "storage cannot be set after initialisation"
        raise TypeError(msg)

    @property
    def modified(self) -> bool:
        """collection is a modification of underlying storage"""
        sr = self._slice_record
        changed_slice = sr.start != 0 or len(sr) != self.storage.align_len
        return changed_slice or _names_differ_from_storage(
            self.name_map, self.storage.names
        )

    @property
    def array_seqs(self) -> NumpyIntArrayType:
        """Returns a numpy array of sequences, axis 0 is seqs in order
        corresponding to names"""
        if self._array_seqs is None:
            names = [self._name_map[n] for n in self.names]
            # create the dest array dim
            arr_seqs = self._seqs_data.get_pos_range(
                names=names,
                start=self._slice_record.plus_start,
                stop=self._slice_record.plus_stop,
                step=self._slice_record.plus_step,
            )
            if self._slice_record.is_reversed:
                arr_seqs = arr_seqs[:, ::-1].copy()
                if self.moltype.is_nucleic:
                    for i in range(arr_seqs.shape[0]):
                        arr_seqs[i] = self.moltype.complement(arr_seqs[i])

            arr_seqs.flags.writeable = False  # make sure data is immutable
            self._array_seqs = arr_seqs

        return self._array_seqs

    @property
    def positions(self) -> list[list[str]]:
        # refactor: design   # noqa: ERA001, RUF100
        # possibly rename to str_positions since we have array_positions
        from_indices = self.moltype.most_degen_alphabet().from_indices
        return [list(from_indices(pos)) for pos in self.array_positions]

    @property
    def array_positions(self) -> NumpyIntArrayType:
        """Returns a numpy array of positions, axis 0 is alignment positions
        columns in order corresponding to names."""
        return self.array_seqs.T

    def renamed_seqs(self, renamer: Callable[[str], str]) -> Self:
        """Returns new alignment with renamed sequences."""
        new = super().renamed_seqs(renamer)

        if self._array_seqs is not None:
            new._array_seqs = self._array_seqs

        return new

    def _unchanged(self, with_metadata: bool = True) -> Self:
        new = super()._unchanged(with_metadata)
        new._array_seqs = self._array_seqs
        return new

    def to_phylip(self) -> str:
        """
        Return collection in PHYLIP format and mapping to sequence ids

        Notes
        -----
        raises exception if sequences do not all have the same length
        """
        phylip = c3_plugin.get_seq_format_writer_plugin(format_name="phylip")
        return phylip.formatted(self)

    @overload
    def to_dict(self) -> dict[str, str]: ...
    @overload
    def to_dict(self, as_array: Literal[False]) -> dict[str, str]: ...
    @overload
    def to_dict(self, as_array: Literal[True]) -> dict[str, NumpyIntArrayType]: ...

    def to_dict(
        self, as_array: bool = False
    ) -> dict[str, str] | dict[str, NumpyIntArrayType]:
        """Return a dictionary of sequences.

        Parameters
        ----------
        as_array
            if True, sequences are returned as numpy arrays, otherwise as strings
        """
        arrayseqs = self.array_seqs
        if as_array:
            return {n: arrayseqs[i] for i, n in enumerate(self.names)}

        return {
            n: self.storage.alphabet.from_indices(arrayseqs[i])
            for i, n in enumerate(self.names)
        }

    def to_rich_dict(self) -> dict[str, Any]:
        """returns a json serialisable dict"""
        kwargs = self._get_init_kwargs()
        kwargs.pop("slice_record")  # slice is realised
        kwargs["moltype"] = self.moltype.label
        kwargs["metadata"] = self.metadata_to_save()
        kwargs.pop("annotation_db", None)  # we dont serialise the annotation db
        kwargs.pop(
            "offset",
            None,
        )  # no need for offset since annotation db is not serialised
        kwargs.pop("seqs_data")

        seqs = {self._name_map[s.name]: str(s) for s in self.seqs}
        return {
            "init_args": kwargs,
            "type": get_object_provenance(self),
            "version": __version__,
            "seqs": seqs,
        }

    @classmethod
    def from_rich_dict(cls, data: dict[str, Any]) -> Alignment:
        init_args = dict(data["init_args"])
        init_args.pop("annotation_db", None)
        _upgrade_legacy_kwargs(init_args)
        return make_aligned_seqs(data["seqs"], **init_args)

    def to_html(
        self,
        name_order: PySeq[str] | None = None,
        wrap: int = 60,
        limit: int | None = None,
        colors: Mapping[str, str] | None = None,
        font_size: int = 12,
        font_family: str = "Lucida Console",
        *,
        ref_name: str = "longest",
        **kwargs: str,
    ) -> str:
        """returns html with embedded styles for sequence colouring

        Parameters
        ----------
        name_order
            order of names for display.
        wrap
            number of alignment columns per row
        limit
            truncate alignment to this length
        ref_name
            Name of an existing sequence or 'longest'. If the latter, the
            longest sequence (excluding gaps and ambiguities) is selected as the
            reference.
        colors
            {character
            moltype.
        font_size
            in points. Affects labels and sequence and line spacing
            (proportional to value)
        font_family
            string denoting font family

        Examples
        --------

        In a jupyter notebook, this code is used to provide the representation.

        .. code-block:: python

            aln  # is rendered by jupyter

        You can directly use the result for display in a notebook as

        .. code-block:: python

            from IPython.core.display import HTML

            HTML(aln.to_html())
        """
        css, styles = self.moltype.get_css_style(
            colors=colors,
            font_size=font_size,
            font_family=font_family,
        )
        if name_order:
            selected = self.take_seqs(name_order)
            name_order = list(name_order)
        else:
            name_order = list(self.names)
            ref_name = ref_name or "longest"
            selected = self

        if ref_name == "longest":
            lengths = selected.get_lengths(include_ambiguity=False, allow_gap=False)

            length_names: defaultdict[int, list[str]] = defaultdict(list)
            for n, l in lengths.items():
                length_names[l].append(cast("str", n))

            longest = max(length_names)
            ref = min(length_names[longest])

        else:
            if ref_name not in selected.names:
                msg = f"Unknown sequence name {ref_name}"
                raise ValueError(msg)
            ref = ref_name

        name_order.remove(ref)
        name_order.insert(0, ref)

        if limit is None:
            names, output = selected._get_raw_pretty(name_order)
        else:
            names, output = selected[:limit]._get_raw_pretty(name_order)

        refname = names[0]
        refseq = output[refname]
        seqlen = len(refseq)

        if selected.moltype.gaps:
            gaps = "".join(selected.moltype.gaps)
            start_gap = re.search(f"^[{gaps}]+", "".join(refseq))
            end_gap = re.search(f"[{gaps}]+$", "".join(refseq))
            start = 0 if start_gap is None else start_gap.end()
            end = seqlen if end_gap is None else end_gap.start()
        else:
            start = 0
            end = seqlen

        seq_style: list[str] = []
        template = '<span class="%s">%%s</span>'
        styled_seqs: defaultdict[str, list[str]] = defaultdict(list)
        for i in range(seqlen):
            char = refseq[i]
            if i < start or i >= end:
                style = f"terminal_ambig_{selected.moltype.label}"
            else:
                style = styles[char]

            seq_style.append(template % style)
            styled_seqs[refname].append(seq_style[-1] % char)

        for name in names:
            if name == refname:
                continue

            seq: list[str] = []
            for i, c in enumerate(output[name]):
                if c == ".":
                    s = seq_style[i] % c
                else:
                    s = template % (styles[c])
                    s = s % c
                seq.append(s)

            styled_seqs[name] = seq

        # make a html table
        seqs = numpy.array([styled_seqs[n] for n in names], dtype="O")
        table = ["<table>"]
        seq_ = "<td>%s</td>"
        label_ = '<td class="label">%s</td>'
        num_row_ = '<tr class="num_row"><td></td><td><b>{:,d}</b></td></tr>'
        for i in range(0, seqlen, wrap):
            table.append(num_row_.format(i))
            seqblock = seqs[:, i : i + wrap].tolist()
            for n, s in zip(names, seqblock, strict=False):
                s = "".join(s)
                row = "".join([label_ % n, seq_ % s])
                table.append(f"<tr>{row}</tr>")
        table.append("</table>")
        if (limit and limit < len(selected)) or (
            name_order and len(name_order) < len(selected.names)
        ):
            summary = (
                f"{self.num_seqs} x {len(self)} (truncated to "
                f"{len(name_order) if name_order else len(selected.names)} x "
                f"{limit or len(selected)}) {selected.moltype.label} alignment"
            )
        else:
            summary = (
                f"{self.num_seqs} x {len(self)} {selected.moltype.label} alignment"
            )

        text = [
            "<style>",
            ".c3align table {margin: 10px 0;}",
            ".c3align td { border: none !important; text-align: left !important; }",
            ".c3align tr:not(.num_row) td span {margin: 0 2px;}",
            ".c3align tr:nth-child(even) {background: #f7f7f7;}",
            ".c3align .num_row {background-color:rgba(161, 195, 209, 0.5) !important; border-top: solid 1px black; }",
            ".c3align .label { font-size: %dpt ; text-align: right !important; "
            "color: black !important; padding: 0 4px; display: table-cell !important; "
            "font-weight: normal !important; }" % font_size,
            "\n".join([f".c3align {style}" for style in css]),
            "</style>",
            '<div class="c3align">',
            "\n".join(table),
            f"<p><i>{summary}</i></p>",
            "</div>",
        ]
        return "\n".join(text)

    def _get_raw_pretty(
        self, name_order: PySeq[str] | None
    ) -> tuple[PySeq[str], defaultdict[str, list[str]]]:
        """returns dict {name: seq, ...} for pretty print"""
        if name_order is not None:
            assert set(name_order) <= set(self.names), "names don't match"

        output: defaultdict[str, list[str]] = defaultdict(list)
        names: PySeq[str] = name_order or self.names
        num_seqs = len(names)

        seqs = [str(self.seqs[name]) for name in names]
        positions = list(zip(*seqs, strict=False))

        for position in positions:
            ref = position[0]
            output[names[0]].append(ref)
            for seq_num in range(1, num_seqs):
                val = "." if position[seq_num] == ref else position[seq_num]
                output[names[seq_num]].append(val)

        return names, output

    def to_pretty(
        self,
        name_order: list[str] | None = None,
        wrap: int | None = None,
    ) -> str:
        """returns a string representation of the alignment in pretty print format

        Parameters
        ----------
        name_order
            order of names for display.
        wrap
            maximum number of printed bases
        """
        names, output = self._get_raw_pretty(name_order=name_order)
        label_width = max(list(map(len, names)))
        name_template = f"{{:>{label_width}}}"
        display_names = {n: name_template.format(n) for n in names}

        def make_line(label: str, seq: str) -> str:
            return f"{label}    {seq}"

        result: list[str]

        if wrap is None:
            result = [make_line(display_names[n], "".join(output[n])) for n in names]
            return "\n".join(result)

        align_length = len(self)
        result = []
        for start in range(0, align_length, wrap):
            for n in names:
                result.append(
                    make_line(
                        display_names[n],
                        "".join(output[n][start : start + wrap]),
                    ),
                )

            result.append("")

        if result and not result[-1]:
            del result[-1]

        return "\n".join(result)

    def degap(
        self,
        storage_backend: str | None = None,
        *,
        with_metadata: bool = True,
        **kwargs: Any,
    ) -> SequenceCollection:
        """returns collection sequences without gaps or missing characters.

        Parameters
        ----------
        storage_backend
            name of the storage backend to use for the SeqsData object, defaults to
            cogent3 builtin.
        with_metadata
            if False, the result has no metadata
        kwargs
            keyword arguments for the storage driver

        Notes
        -----
        The returned collection will not retain an annotation_db if present.
        """
        # because SequenceCollection does not track slice operations, we need
        # to apply any slice record to the underlying data
        sr = self._slice_record
        data, kw = self._seqs_data.get_ungapped(
            name_map=self._name_map,
            start=sr.plus_start,
            stop=sr.plus_stop,
            step=sr.plus_step,
        )
        kwargs = kw | kwargs
        # the SeqsData classes will return the data corresponding to the slice,
        # however, will not reverse or complement the data if the step is
        # negative. We do this here.
        data = (
            {
                name: _complement_if_nucleic(self.moltype, seq[::-1])
                for name, seq in data.items()
            }
            if sr.step < 0
            else data
        )
        kwargs["annotation_db"] = self._annotation_db
        kwargs["storage_backend"] = storage_backend
        return make_unaligned_seqs(
            data,
            moltype=self.moltype,
            metadata=self._metadata_for(with_metadata, None),
            **kwargs,
        )

    def get_gapped_seq(
        self,
        seqname: str,
        recode_gaps: bool = False,
    ) -> c3_sequence.Sequence:
        """Return a gapped Sequence object for the specified seqname.


        Parameters
        ----------
        seqname
            sequence name
        recode_gaps
            if True, gap characters are replaced by the most general
            ambiguity code, e.g. N for DNA and RNA

        Notes
        -----
        This method breaks the connection to the annotation database.
        """
        s: c3_sequence.Sequence | str = self.seqs[seqname].gapped_seq
        if recode_gaps:
            s = str(s)
            non_ambig = list(self.moltype)
            ambig = self.moltype.degenerate_from_seq(non_ambig)
            for gapchar in self.moltype.gaps:
                s = s.replace(gapchar, ambig)

        return self.moltype.make_seq(seq=s, name=seqname)

    @extend_docstring_from(SequenceCollection.get_translation)
    def get_translation(
        self,
        gc: GeneticCodeTypes = 1,
        incomplete_ok: bool = False,
        include_stop: bool = False,
        trim_stop: bool = True,
        *,
        with_metadata: bool = True,
        **kwargs: Any,
    ) -> Self:
        if not self.moltype.is_nucleic:
            msg = f"moltype must be a DNA/RNA, not {self.moltype.name!r}"
            raise c3_moltype.MolTypeError(msg)

        if not trim_stop or include_stop:
            seqs = self
        else:
            # only the sequences of this intermediate are used
            seqs = self.trim_stop_codons(
                gc=gc, strict=not incomplete_ok, with_metadata=False
            )

        translated: dict[str, NumpyIntArrayType] = {}
        for seqname in seqs.names:
            seq = cast(
                "c3_sequence.NucleicAcidSequenceBase", seqs.get_gapped_seq(seqname)
            )
            pep = seq.get_translation(
                gc,
                incomplete_ok=incomplete_ok,
                include_stop=include_stop,
                trim_stop=trim_stop,
            )
            translated[self.name_map[seqname]] = numpy.array(pep)

        pep_moltype = c3_moltype.get_moltype(
            "protein_with_stop" if include_stop else "protein",
        )
        seqs_data = self._seqs_data.from_seqs(
            data=translated,
            alphabet=pep_moltype.most_degen_alphabet(),
            offset=None,
        )
        return self.__class__(
            seqs_data=seqs_data,
            moltype=pep_moltype,
            name_map=self._name_map,
            metadata=self._metadata_for(with_metadata, seqs_data),
            **kwargs,
        )

    def trim_stop_codons(
        self,
        gc: GeneticCodeTypes = 1,
        strict: bool = False,
        *,
        with_metadata: bool = True,
        **kwargs: Any,
    ) -> Self:
        from cogent3.core.genetic_code import get_code

        # refactor: array   # noqa: ERA001, RUF100
        if not self.has_terminal_stop(gc=gc, strict=strict):
            return self._unchanged(with_metadata)

        # define a regex for finding stop codons followed by terminal gaps
        gc = get_code(gc)
        gaps = "".join(self.moltype.gaps)
        pattern = f"({'|'.join(gc['*'])})[{gaps}]*$"
        terminal_stop = re.compile(pattern)

        data = self.to_dict()
        result: dict[str, str] = {}
        for name, seq in data.items():
            if match := terminal_stop.search(seq):
                diff = len(seq) - match.start()
                seq = terminal_stop.sub("-" * diff, seq)

            result[self.name_map[name]] = seq

        seqs_data = self._seqs_data.from_seqs(
            data=result,
            alphabet=self.moltype.most_degen_alphabet(),
        )
        init_kwargs = self._get_init_kwargs()
        init_kwargs["seqs_data"] = seqs_data
        init_kwargs["metadata"] = self._metadata_for(with_metadata, seqs_data)
        init_kwargs.pop("slice_record", None)
        init_kwargs |= kwargs
        return self.__class__(**init_kwargs)

    def rc(self) -> Self:
        """Returns the reverse complement of all sequences in the alignment.
        A synonym for reverse_complement.

        Raises MolTypeError if the moltype is not DNA or RNA.
        """
        _require_nucleic(self.moltype)
        init_kwargs = self._get_init_kwargs()
        init_kwargs["slice_record"] = self._slice_record[::-1]
        return self.__class__(**init_kwargs)

    def distance_matrix(
        self,
        calc: str = "pdist",
        drop_invalid: bool = False,
        parallel: bool = False,
        **kwargs: bool,
    ) -> DistanceMatrix:
        """Returns pairwise distances between sequences.

        Parameters
        ----------
        calc
            a pairwise distance calculator name. Presently only
            'pdist', 'jc69', 'tn93', 'hamming', 'paralinear', 'logdet' are
            supported.
        drop_invalid
            If True, sequences for which a pairwise distance could not be
            calculated are excluded. If False, an ArithmeticError is raised if
            a distance could not be computed on observed data.
        kwargs
            passed unchanged to the calculator, e.g. include_ambiguity=True
            (include sites with ambiguity codes) or use_tk_adjustment=True
            for 'logdet'. A calculator raises TypeError for keywords it does
            not accept.
        """
        from cogent3.evolve.pairwise_distance_numba import get_distance_calculator

        calculator = get_distance_calculator(calc)
        try:
            result = calculator(
                self, invalid_raises=not drop_invalid, parallel=parallel, **kwargs
            )
        except ArithmeticError as e:
            msg = "not all pairwise distances could be computed, try drop_invalid=True"
            raise ArithmeticError(msg) from e

        if drop_invalid:
            result = result.drop_invalid()

        return result

    def make_feature(
        self,
        *,
        feature: FeatureDataType,
        on_alignment: bool | None = None,
        **kwargs: bool | None,
    ) -> Feature[Alignment]:
        """
        create a feature on named sequence, or on the alignment itself

        Parameters
        ----------
        feature
            a dict with all the necessary data rto construct a feature
        on_alignment
            the feature is in alignment coordinates, incompatible with setting
            'seqid'. Set to True if 'seqid' not provided.

        Returns
        -------
        Feature

        Raises
        ------
        ValueError if define a 'seqid' not on alignment or use 'seqid' and
        on_alignment.

        Notes
        -----
        To get a feature AND add it to annotation_db, use add_feature().
        """
        if on_alignment is None:
            on_alignment = feature.pop("on_alignment", None)  # type: ignore[misc]

        if not on_alignment and feature["seqid"]:
            return self.seqs[feature["seqid"]].make_feature(feature, self)

        feature["seqid"] = cast("str", cast("str | None", feature.get("seqid", None)))
        # there's no sequence to bind to, the feature is directly on self
        revd = Strand.from_value(feature.pop("strand", None)) is Strand.MINUS  # type: ignore[misc]
        feature["strand"] = Strand.MINUS.value if revd else Strand.PLUS.value
        fmap = FeatureMap.from_locations(
            locations=feature.pop("spans"),  # type: ignore[misc]
            parent_length=len(self),
        )
        if revd:
            fmap = fmap.nucleic_reversed()
        return Feature[Alignment](parent=self, map=fmap, **feature)  # type: ignore[misc]

    def add_feature(
        self,
        *,
        seqid: str | None = None,
        biotype: str,
        name: str,
        spans: list[tuple[int, int]],
        parent_id: str | None = None,
        strand: str | int = "+",
        on_alignment: bool | None = None,
        **kwargs: bool | None,
    ) -> Feature[Alignment]:
        """
        add feature on named sequence, or on the alignment itself

        Parameters
        ----------
        seqid
            sequence name, incompatible with on_alignment
        parent_id
            name of the parent feature
        biotype
            biological type, e.g. CDS
        name
            name of the feature
        spans
            plus strand coordinates of feature
        strand
            '+' (default) or '-'
        on_alignment
            the feature is in alignment coordinates, incompatible with setting
            seqid. Set to True if seqid not provided.

        Returns
        -------
        Feature

        Raises
        ------
        ValueError if define a seqid not on alignment or use seqid and
        on_alignment.
        """
        del kwargs

        if seqid and on_alignment is None:
            on_alignment = False
        elif not on_alignment:
            on_alignment = on_alignment is None

        if seqid and on_alignment:
            msg = "seqid and on_alignment are incomatible"
            raise ValueError(msg)

        if seqid and seqid not in self.names:
            msg = f"unknown {seqid=}"
            raise ValueError(msg)

        feature = {k: v for k, v in locals().items() if k != "self"}
        feature["strand"] = Strand.from_value(strand).value
        # property ensures db is created
        self.annotation_db.add_feature(**feature)
        for discard in ("on_alignment", "parent_id"):
            feature.pop(discard, None)
        return self.make_feature(
            feature=cast("FeatureDataType", feature), on_alignment=on_alignment
        )

    def _get_seq_features(
        self,
        *,
        seqid: str | None = None,
        biotype: str | None = None,
        name: str | None = None,
        allow_partial: bool = False,
        limit: int | None = None,
    ) -> Iterator[Feature[Alignment]]:
        """yields Feature instances

        Parameters
        ----------
        seqid
            limit search to features on this named sequence, defaults to search all
        biotype
            biotype of the feature, e.g. CDS, gene
        name
            name of the feature
        allow_partial
            allow features partially overlaping self
        limit
            maximum total number of features to yield across all sequences.
            If None, all matching features are returned.

        Notes
        -----
        When dealing with a nucleic acid moltype, the returned features will
        yield a sequence segment that is consistently oriented irrespective
        of strand of the current instance.
        """
        if not self.has_annotation_db():
            return None

        seqid_to_seqname = {v: k for k, v in self._name_map.items()}

        seqids: PySeq[str] | None = [seqid] if isinstance(seqid, str) else seqid
        if seqids is None:
            seqids = tuple(seqid_to_seqname)
        elif set(seqids) & set(self.names):
            # we've been given seq names, convert to parent names
            seqids = [self.seqs[seqid].parent_coordinates()[0] for seqid in seqids]
        elif not (seqids and set(seqids) <= seqid_to_seqname.keys()):
            msg = f"unknown {seqid=}"
            raise ValueError(msg)

        yielded = 0
        for seqid in seqids:
            seqname = seqid_to_seqname[seqid]
            seq = self.seqs[seqname]
            # we use parent seqid
            parent_id, start, stop, _ = seq.parent_coordinates(apply_offset=False)
            # we get the annotation offset from storage
            # because we need it to adjust the returned feature spans
            # to the alignment coordinates
            offset = self.storage.offset.get(seqid, 0)

            remaining = None if limit is None else limit - yielded
            for feature in self.annotation_db.get_features_matching(
                seqid=parent_id,
                biotype=biotype,
                name=name,
                on_alignment=False,
                allow_partial=allow_partial,
                start=start + offset,
                stop=stop + offset,
                limit=remaining,
            ):
                if offset:
                    feature["spans"] = (numpy.array(feature["spans"]) - offset).tolist()
                # passing self only used when self is an Alignment
                yield seq.make_feature(feature, self)
                yielded += 1
                if limit is not None and yielded >= limit:
                    return

    def get_features(
        self,
        *,
        seqid: str | Iterator[str] | None = None,
        biotype: str | tuple[str, ...] | list[str] | set[str] | None = None,
        name: str | None = None,
        allow_partial: bool = False,
        on_alignment: bool | None = None,
        limit: int | None = None,
        **kwargs: Any,
    ) -> Iterator[Feature[Alignment]]:
        """yields Feature instances

        Parameters
        ----------
        seqid
            limit search to features on this named sequence, defaults to search all
        biotype
            biotype of the feature, e.g. CDS, gene
        name
            name of the feature
        on_alignment
            limit query to features on Alignment, ignores sequences. Ignored on
            SequenceCollection instances.
        allow_partial
            allow features partially overlaping self
        limit
            maximum total number of features to yield across sequence-level
            and alignment-level features. If None, all matching features
            are returned. Must be positive.

        Notes
        -----
        When dealing with a nucleic acid moltype, the returned features will
        yield a sequence segment that is consistently oriented irrespective
        of strand of the current instance.
        """
        del kwargs

        if not self.has_annotation_db() or not len(self._annotation_db):
            return None

        if limit is not None and limit <= 0:
            msg = f"limit must be positive, got {limit!r}"
            raise ValueError(msg)

        remaining = limit
        if not on_alignment:
            for feature in self._get_seq_features(
                seqid=cast("str | None", seqid),
                biotype=cast("str | None", biotype),
                name=name,
                allow_partial=allow_partial,
                limit=remaining,
            ):
                yield feature
                if remaining is not None:
                    remaining -= 1

        if on_alignment == False:  # noqa: E712
            return

        if remaining == 0:
            return

        seq_map = None
        strand: int | str | None
        for record in self.annotation_db.get_features_matching(
            biotype=biotype,
            name=name,
            on_alignment=True,
            allow_partial=allow_partial,
            limit=remaining,
        ):
            on_al = cast("bool", record.pop("on_alignment", True))  # type: ignore[misc]
            if seq_map is None:
                seq_map = self.seqs[0].map.to_feature_map()
                *_, strand = self.seqs[0].seq.parent_coordinates()
            else:
                strand = record.pop("strand", None)  # type: ignore[misc]
            spans = seq_map.relative_position(numpy.array(record["spans"]))
            record["spans"] = spans.tolist()
            record["strand"] = cast("int", Strand.from_value(strand).value)
            yield self.make_feature(feature=record, on_alignment=on_al)

    def is_ragged(self) -> bool:
        """by definition False for an Alignment"""
        return False

    def get_lengths(
        self,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
    ) -> DictArray:
        counts = numpy.zeros(len(self.names), dtype=int)
        if not allow_gap:
            gap_counts = self.count_gaps_per_seq()

        if not include_ambiguity:
            amb_counts = self.count_ambiguous_per_seq()
        aln_len = len(self)
        for idx, n in enumerate(self.names):
            length = aln_len
            if not allow_gap:
                length -= cast("int", gap_counts[n])
            if not include_ambiguity:
                length -= cast("int", amb_counts[n])
            counts[idx] = length

        return DictArray.from_array_names(counts, self.names)

    def counts_per_seq(
        self,
        motif_length: int = 1,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
        exclude_unobserved: bool = False,
        warn: bool = False,
    ) -> MotifCountsArray | None:
        """counts of non-overlapping motifs per sequence

        Parameters
        ----------
        motif_length
            number of elements per character.
        include_ambiguity
            if True, motifs containing ambiguous characters
            from the seq moltype are included. No expansion of those is attempted.
        allow_gap
            if True, motifs containing a gap character are included.
        exclude_unobserved
            if False, all canonical states included
        warn
            warns if motif_length > 1 and alignment trimmed to produce
            motif columns
        """
        length = (len(self) // motif_length) * motif_length
        if not length:
            l_motifs = list(self.moltype)
            l_counts: NumpyIntArrayType = numpy.zeros(
                (len(self.names), len(l_motifs)), dtype=int
            )
            return MotifCountsArray(l_counts, l_motifs, row_indices=self.names)

        if warn and len(self) != length:
            warnings.warn(f"trimmed {len(self) - length}", UserWarning, stacklevel=2)

        counts: list[CategoryCounter[str | bytes]] = []
        motifs: set[str | bytes] = set()
        for name in self.names:
            seq = self.get_gapped_seq(name)
            c = seq.counts(
                motif_length=motif_length,
                include_ambiguity=include_ambiguity,
                allow_gap=allow_gap,
            )
            motifs.update(c.keys())
            counts.append(c)

        # if type motifs not same as type element in moltype
        if not exclude_unobserved:
            motifs.update(self.moltype.alphabet.get_kmer_alphabet(motif_length))

        motifs_list = sorted(motifs)
        if not motifs_list:
            return None

        final_counts = [c.tolist(motifs_list) for c in counts]
        return MotifCountsArray(final_counts, motifs_list, row_indices=self.names)

    def count_ambiguous_per_seq(self) -> DictArray:
        """Return the counts of ambiguous characters per sequence as a DictArray."""
        gap_index = cast("int", self.moltype.most_degen_alphabet().gap_index)
        if gap_index is None:
            counts = numpy.zeros(len(self.names), dtype=int)
            return DictArray.from_array_names(counts, self.names)

        ambigs_pos = self.array_seqs > gap_index
        ambigs = ambigs_pos.sum(axis=1)
        return DictArray.from_array_names(ambigs, self.names)

    def strand_symmetry(self, motif_length: int = 1) -> dict[str, TestResult]:
        """returns dict of strand symmetry test results per ungapped seq"""
        return {
            s.name: cast("c3_sequence.NucleicAcidSequenceBase", s.seq).strand_symmetry(
                motif_length=motif_length
            )
            for s in self.seqs
        }

    @override
    def duplicated_seqs(self) -> list[list[str]]:
        """returns the names of duplicated sequences

        Notes
        -----
        The gapped sequence is used.
        """
        if not len(self):
            # all have zero lengths
            return [] if self.num_seqs < 2 else [list(self.names)]

        return super().duplicated_seqs()

    @override
    @extend_docstring_from(CollectionBase.add_seqs)
    def add_seqs(
        self,
        seqs: Mapping[str, str | bytes | NumpyIntArrayType],
        *,
        force_unique_keys: bool = True,
        with_metadata: bool = True,
        as_displayed: bool = True,
    ) -> Self:
        sr = self._slice_record
        if sr.plus_step != 1 or len(sr) != sr.parent_len:
            msg = "cannot add sequences to a sliced alignment"
            raise ValueError(msg)
        return super().add_seqs(
            seqs,
            force_unique_keys=force_unique_keys,
            with_metadata=with_metadata,
            as_displayed=as_displayed,
        )

    @property
    @override
    def _displays_reversed(self) -> bool:
        return self._slice_record.is_reversed

    def alignment_quality(self, app_name: str = "ic_score", **kwargs: Any) -> float:
        """
        Computes the alignment quality using the indicated app

        Parameters
        ----------
        app_name
            name of an alignment score calculating app, e.g. 'ic_score',
            'cogent3_score', 'sp_score'

        kwargs
            keyword arguments to be passed to the app. Use
            ``cogent3.app_help(app_name)`` to see the available options.

        Returns
        -------
        float or a NotCompleted instance if the score could not be computed
        """
        app = cogent3.get_app(app_name, **kwargs)
        return app(self)

    def iter_positions(
        self,
        pos_order: list[int | slice | FeatureMap] | range | None = None,
    ) -> Iterator[list[str]]:
        """Iterates over positions in the alignment, in order.

        Parameters
        ----------
        pos_order
            list of indices specifying the column order. If None, the
            positions are iterated in order.

        Returns
        -------
        yields lists of elemenets for each position (column) in the alignment
        """
        # refactor: array   # noqa: ERA001, RUF100
        # this could also iter columns of indices as a numpy array - could be an optional arg
        # refactor: add motif_length argument
        pos_order = pos_order or range(len(self))
        for pos in pos_order:
            yield [str(self[seq][pos]) for seq in self.names]

    def get_position_indices(
        self,
        f: Callable[[PySeq[str]], bool],
        negate: bool = False,
    ) -> list[int]:
        """Returns list of column indices for which f(col) is True.

        Parameters
        ----------
        f
          function that returns true/false given an alignment position
        negate
          if True, not f() is used
        """
        # refactor:
        # type hint for f
        # implement native
        new_f = negate_condition(f) if negate else f

        # refactor: design   # noqa: ERA001, RUF100
        # use array_positions here
        return [i for i, col in enumerate(self.positions) if new_f(col)]

    def take_positions(
        self,
        cols: list[int] | NumpyIntArrayType,
        negate: bool = False,
        *,
        with_metadata: bool = True,
    ) -> Self:
        """Returns new Alignment containing only specified positions.

        Parameters
        ----------
        cols
            list of column indices to keep
        negate
            if True, all columns except those in cols are kept
        with_metadata
            if False, the result has no metadata
        """
        # refactor: array - use array operations throughout method
        if negate:
            col_lookup = dict.fromkeys(cols)
            cols = [i for i in range(len(self)) if i not in col_lookup]

        new_data = {
            self.name_map[aligned.name]: numpy.array(aligned).take(cols)
            for aligned in self.seqs
        }
        seqs_data = self._seqs_data.from_seqs(
            data=new_data,
            alphabet=self.moltype.most_degen_alphabet(),
        )
        kwargs = self._get_init_kwargs()
        kwargs["seqs_data"] = seqs_data
        kwargs["metadata"] = self._metadata_for(with_metadata, seqs_data)
        kwargs.pop("annotation_db", None)
        kwargs.pop("slice_record", None)
        return self.__class__(**kwargs)

    def take_positions_if(
        self,
        f: Callable[[PySeq[str]], bool],
        negate: bool = False,
        *,
        with_metadata: bool = True,
    ) -> Self:
        """Returns new Alignment containing cols where f(col) is True."""
        return self.take_positions(
            self.get_position_indices(f, negate=negate), with_metadata=with_metadata
        )

    def get_gap_array(self, include_ambiguity: bool = True) -> npt.NDArray[numpy.bool]:
        """returns bool array with gap state True, False otherwise

        Parameters
        ----------
        include_ambiguity
            if True, ambiguity characters that include the gap state are
            included
        """
        alpha = self.moltype.most_degen_alphabet()
        gapped = self.array_seqs == alpha.gap_index
        if include_ambiguity:
            gapped = gapped | (self.array_seqs == alpha.missing_index)
        return gapped

    def iupac_consensus(self, allow_gap: bool = True) -> str:
        """Returns string containing IUPAC consensus sequence of the alignment."""
        exclude: set[str] = set() if allow_gap else set(self.moltype.gaps)
        consensus: list[str] = []
        degen = self.moltype.degenerate_from_seq
        for col in self.iter_positions():
            diff = set(col) - exclude
            consensus.append(degen("".join(diff)))
        return "".join(consensus)

    def majority_consensus(self) -> c3_sequence.Sequence:
        """Returns consensus sequence containing most frequent item at each
        position."""
        states: list[str] = []
        data: zip[tuple[str, ...]] = zip(*map(str, self.seqs), strict=False)
        for pos in data:
            pos_counts = CategoryCounter(pos)
            states.append(pos_counts.mode)

        return self.moltype.make_seq(seq="".join(states))

    def counts_per_pos(
        self,
        motif_length: int = 1,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
        warn: bool = False,
    ) -> MotifCountsArray:
        """return MotifCountsArray of counts per position

        Parameters
        ----------
        motif_length
            number of elements per character.
        include_ambiguity
            if True, motifs containing ambiguous characters from the seq moltype
            are included. No expansion of those is attempted.
        allow_gap
            if True, motifs containing a gap character are included.
        warn
            warns if motif_length > 1 and alignment trimmed to produce
            motif columns
        """
        # refactor: performance   # noqa: ERA001, RUF100
        # use self.variable_positions and a numba decorated
        # function for counting k-mers the latter should allow returning the
        # first allowed state for when position is not variable

        align_len = len(self._slice_record)
        length = (align_len // motif_length) * motif_length
        if warn and align_len != length:
            warnings.warn(f"trimmed {align_len - length}", UserWarning, stacklevel=2)

        data = list(self.to_dict().values())
        alpha = cast(
            "tuple[str, ...]",
            self.moltype.alphabet.get_kmer_alphabet(motif_length),
        )
        all_motifs: set[str] = set()
        exclude_chars: set[str] = set()
        if not allow_gap:
            exclude_chars.update(cast("str", self.moltype.gap))

        if not include_ambiguity and self.moltype.degen_alphabet:
            ambigs = [
                c
                for c, v in cast(
                    "dict[str, frozenset[str]]", self.moltype.ambiguities
                ).items()
                if len(v) > 1
            ]
            exclude_chars.update(ambigs)

        result: list[CategoryCounter[str]] = []
        for i in range(0, align_len - motif_length + 1, motif_length):
            counts = CategoryCounter([s[i : i + motif_length] for s in data])
            all_motifs.update(list(counts))
            result.append(counts)

        if all_motifs:
            alpha += tuple(sorted(set(alpha) ^ all_motifs))

        if exclude_chars:
            # this additional clause is required for the bytes moltype
            # That moltype includes '-' as a character
            alpha = tuple(m for m in alpha if not (set(m) & exclude_chars))

        final_result = [counts.tolist(alpha) for counts in result]

        return MotifCountsArray(final_result, alpha)

    def probs_per_pos(
        self,
        motif_length: int = 1,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
        warn: bool = False,
    ) -> MotifFreqsArray:
        """returns MotifFreqsArray per position"""
        counts = self.counts_per_pos(
            motif_length=motif_length,
            include_ambiguity=include_ambiguity,
            allow_gap=allow_gap,
            warn=warn,
        )
        return counts.to_freq_array()

    def entropy_per_pos(
        self,
        motif_length: int = 1,
        include_ambiguity: bool = False,
        allow_gap: bool = False,
        warn: bool = False,
    ) -> NumpyFloatArrayType:
        """returns shannon entropy per position"""
        # if the current alignment is very long, we chunk this
        # in case a backend is being used that stores contents on
        # disk by sequence
        probs = self.probs_per_pos(
            motif_length=motif_length,
            include_ambiguity=include_ambiguity,
            allow_gap=allow_gap,
            warn=warn,
        )
        return probs.entropy()

    def count_gaps_per_pos(self, include_ambiguity: bool = True) -> DictArray:
        """return counts of gaps per position as a DictArray

        Parameters
        ----------
        include_ambiguity
            if True, ambiguity characters that include the gap state are
            included
        """
        gap_array = self.get_gap_array(include_ambiguity=include_ambiguity)
        darr = DictArrayTemplate(range(len(self)))

        result = gap_array.sum(axis=0)
        return darr.wrap(result)

    def count_gaps_per_seq(
        self,
        induced_by: bool = False,
        unique: bool = False,
        include_ambiguity: bool = True,
        drawable: str | None = None,
    ) -> DictArray:
        """return counts of gaps per sequence as a DictArray

        Parameters
        ----------
        induced_by
            a gapped column is considered to be induced by a seq if the seq
            has a non-gap character in that column.
        unique
            count is limited to gaps uniquely induced by each sequence
        include_ambiguity
            if True, ambiguity characters that include the gap state are
            included
        drawable
            if True, resulting object is capable of plotting data via specified
            plot type 'bar', 'box' or 'violin'
        """
        from cogent3.draw.drawable import Drawable

        gap_array = self.get_gap_array(include_ambiguity=include_ambiguity)
        darr = DictArrayTemplate(self.names)

        if unique:
            # we identify cols with a single non-gap character
            gap_cols = gap_array.sum(axis=0) == self.num_seqs - 1
            gap_array = gap_array[:, gap_cols] == False  # noqa
        elif induced_by:
            # identify all columns with gap opposite
            gap_cols = gap_array.sum(axis=0) > 0
            gap_array = gap_array[:, gap_cols] == False  # noqa
        else:
            gap_cols = gap_array.sum(axis=0) > 0
            gap_array = gap_array[:, gap_cols]

        result = darr.wrap(gap_array.sum(axis=1))
        if drawable:
            drawable = drawable.lower()
            trace_name = pathlib.Path(self.source).name if self.source else None
            draw = Drawable("Gaps Per Sequence", showlegend=False)
            draw.layout |= {"yaxis": {"title": "Gap counts"}}
            if drawable == "bar":
                trace = UnionDict(type="bar", y=result.array, x=self.names)
            else:
                trace = UnionDict(
                    type=drawable,
                    y=result.array,
                    text=self.names,
                    name=trace_name,
                )

            draw.add_trace(trace)
            result = draw.bound_to(result)

        return result

    def variable_positions(
        self,
        include_gap_motif: bool = True,
        include_ambiguity: bool = False,
        motif_length: int = 1,
    ) -> tuple[int, ...]:
        """Return a list of variable position indexes.

        Parameters
        ----------
        include_gap_motif
            if False, sequences with a gap motif in a column are ignored.
        include_ambiguity
            if True, all states are considered.
        motif_length
            if any position within a motif is variable, the entire motif is
            considered variable.

        Returns
        -------
        tuple of integers, if motif_length > 1, the returned positions are
        motif_length long sequential indices.

        Notes
        -----
        Truncates alignment to be modulo motif_length.
        """
        align_len = len(self) // motif_length * motif_length
        # columns is 2D array with alignment columns as rows
        pos = self.storage.variable_positions(
            list(self.name_map.values()),
            start=self._slice_record.plus_start,
            stop=min(self._slice_record.plus_stop, align_len),
            step=self._slice_record.plus_step,
        )
        if not pos.size:
            return ()

        alpha = self.storage.alphabet
        gap_index = alpha.gap_index or len(alpha)
        missing_index = alpha.missing_index or len(alpha)
        if include_gap_motif and include_ambiguity:
            # allow all states
            func: Callable[..., npt.NDArray[numpy.bool]] | None = None
            kwargs = {}
        elif include_gap_motif and self.moltype.gapped_missing_alphabet:
            # allow canonical, gap, missing
            func = _var_pos_canonical_or_gap
            kwargs = {
                "gap_index": gap_index,
                "missing_index": missing_index,
            }
        elif include_ambiguity and self.moltype.degen_alphabet:
            # anything but a gap
            func = _var_pos_not_gap
            kwargs = {
                "gap_index": gap_index,
            }
        else:
            # canonical only
            func = _var_pos_canonical
            kwargs = {
                "gap_index": gap_index,
            }

        indices: npt.NDArray[numpy.bool] = numpy.zeros(align_len, dtype=bool)
        if func is None:
            indices[pos] = True
        else:
            array_seqs = self.storage.get_positions(list(self.name_map.values()), pos)
            indices[pos] = func(array_seqs, **kwargs)

        if self._slice_record.is_reversed:
            # for reverse complement alignments
            # because we have a bool vector entire alignment length
            # just reversing the order is all we need to do since the
            # numpy.where statement will return positions in this new order
            indices = indices[::-1]

        if motif_length > 1:
            var_pos = indices.reshape(-1, motif_length).any(axis=1).repeat(motif_length)
        else:
            var_pos = indices

        var_pos_where = numpy.where(var_pos)[0]
        return tuple(var_pos_where.tolist())

    def omit_bad_seqs(self, quantile: float | None = None) -> Self:
        """Returns new alignment without sequences with a number of uniquely
        introduced gaps exceeding quantile

        Uses count_gaps_per_seq(unique=True) to obtain the counts of gaps
        uniquely introduced by a sequence. The cutoff is the quantile of
        this distribution.

        Parameters
        ----------
        quantile
            sequences whose unique gap count is in a quantile larger than this
            cutoff are excluded. The default quantile is (num_seqs - 1) / num_seqs
        """
        gap_counts = self.count_gaps_per_seq(unique=True)
        quantile = quantile or (self.num_seqs - 1) / self.num_seqs
        cutoff = numpy.quantile(gap_counts.array, quantile)
        names = [name for name, count in gap_counts.items() if count <= cutoff]
        return self.take_seqs(cast("list[str]", names))

    def get_degapped_relative_to(
        self, name: str, *, with_metadata: bool = True
    ) -> Self:
        """Remove all columns with gaps in sequence with given name.

        Parameters
        ----------
        name
            sequence name
        with_metadata
            if False, the result has no metadata

        Notes
        -----
        The returned alignment will not retain an annotation_db if present.
        """

        if name not in self.names:
            msg = f"Alignment missing sequence named {name!r}"
            raise ValueError(msg)

        gapindex = self.moltype.most_degen_alphabet().gap_index
        seqindex = self.names.index(name)
        indices = self.array_seqs[seqindex] != gapindex
        new = self.array_seqs[:, indices]

        new_seq_data = self._seqs_data.from_names_and_array(
            names=self._name_map.values(),
            data=new,
            alphabet=self.moltype.most_degen_alphabet(),
        )
        kwargs = self._get_init_kwargs()
        kwargs["seqs_data"] = new_seq_data
        kwargs["metadata"] = self._metadata_for(with_metadata, new_seq_data)
        kwargs.pop("annotation_db", None)
        kwargs.pop("slice_record", None)
        return self.__class__(**kwargs)

    def matching_ref(self, ref_name: str, gap_fraction: float, gap_run: int) -> Self:
        """Returns new alignment with seqs well aligned with a reference.

        Parameters
        ----------
        ref_name
            name of the sequence to use as the reference
        gap_fraction
            fraction of positions that either have a gap in the
            template but not in the seq or in the seq but not in the template
        gap_run
            number of consecutive gaps tolerated in query relative to
            sequence or sequence relative to query
        """
        template = self.seqs[ref_name]
        gap_filter = make_gap_filter(template, gap_fraction, gap_run)
        return self.take_seqs_if(gap_filter)

    def sliding_windows(
        self,
        window: int,
        step: int,
        start: int | None = None,
        end: int | None = None,
    ) -> Iterator[Alignment]:
        """Generator yielding new alignments of given length and interval.

        Parameters
        ----------
        window
            The length of each returned alignment.
        step
            The interval between the start of the successive windows.
        start
            first window start position
        end
            last window start position
        """
        start = start or 0
        end = len(self) - window + 1 if end is None else end
        end = min(len(self) - window + 1, end)
        if start < end and len(self) - end >= window - 1:
            for pos in range(start, end, step):
                yield self[pos : pos + window]

    def gapped_by_map(
        self, keep: FeatureMap, *, with_metadata: bool = True, **kwargs: Any
    ) -> Self:
        # refactor: docstring   # noqa: ERA001, RUF100
        # TODO: kath, not explicitly tested
        seqs: dict[str, NumpyIntArrayType] = {}
        for seq in self.seqs:
            selected = seq[keep]
            seqs[self.name_map[seq.name]] = numpy.array(selected.gapped_seq)

        seqs_data = self._seqs_data.from_seqs(
            data=seqs,
            alphabet=self.moltype.most_degen_alphabet(),
        )
        init_kwargs = self._get_init_kwargs()
        init_kwargs.pop("annotation_db", None)
        init_kwargs["metadata"] = self._metadata_for(with_metadata, seqs_data)
        init_kwargs |= kwargs
        init_kwargs["seqs_data"] = seqs_data
        init_kwargs.pop("slice_record", None)
        return self.__class__(**init_kwargs)

    def filtered(
        self,
        predicate: Callable[[list[Aligned]], bool],
        motif_length: int = 1,
        drop_remainder: bool = True,
        *,
        with_metadata: bool = True,
        **kwargs: Any,
    ) -> Self:
        """The alignment positions where predicate(column) is true.

        Parameters
        ----------
        predicate
            a callback function that takes an tuple of motifs and returns
            True/False
        motif_length
            length of the motifs the sequences should be split  into, eg. 3 for
            filtering aligned codons.
        drop_remainder
            If length is not modulo motif_length, allow dropping the terminal
            remaining columns
        with_metadata
            if False, the result has no metadata
        """
        # refactor: type hint for predicate
        length = len(self)
        drop = length % motif_length
        if drop != 0 and not drop_remainder:
            msg = f"aligned length not divisible by motif_length={motif_length}"
            raise ValueError(
                msg,
            )
        length -= drop
        kept = numpy.zeros(length, dtype=bool)
        for pos in range(0, length, motif_length):
            seqs = [seq[pos : pos + motif_length] for seq in self.seqs]
            if predicate(seqs):
                kept[pos : pos + motif_length] = True

        indices = numpy.where(kept)[0]

        return self.take_positions(indices.tolist(), with_metadata=with_metadata)

    def no_degenerates(
        self,
        motif_length: int = 1,
        allow_gap: bool = False,
        *,
        with_metadata: bool = True,
    ) -> Self:
        """returns new alignment without degenerate characters

        Parameters
        ----------
        motif_length
            sequences are segmented into units of this size and the segments are
            excluded if they contain degenerate characters.
        allow_gap
            whether gaps are allowed or whether they are treated as a degenerate
            character (latter is default, as most evolutionary modelling treats
            gaps as N).
        with_metadata
            if False, the result has no metadata
        """
        if self.moltype.degen_alphabet is None:
            msg = (
                f"Invalid MolType={self.moltype.label} (no degenerate characters), "
                "create the alignment using DNA, RNA or PROTEIN"
            )
            raise c3_moltype.MolTypeError(
                msg,
            )

        chars = len(self.moltype)

        array_pos = self.array_positions
        # by design, char alphabets are organised such that the canonical
        # characters always occur first, followed by gap, then ambiguity
        # characters. so we can define a cutoff as follows:
        cutoff = chars + 1 if allow_gap else chars
        indices: npt.NDArray[numpy.bool] = cast(
            "npt.NDArray[numpy.bool]", (array_pos < cutoff).all(axis=1)
        )

        if motif_length > 1:
            num_motif = len(self) // motif_length

            if remainder := len(self) % motif_length:
                indices = indices[:-remainder]
                array_pos = array_pos[:-remainder]

            motif_valid = indices.reshape(num_motif, motif_length).all(axis=1).flatten()
            indices = numpy.repeat(motif_valid, motif_length)

        selected = array_pos[indices].T

        aligned_seqs_data = self._seqs_data.from_names_and_array(
            names=self._name_map.values(),
            data=selected,
            alphabet=self.moltype.most_degen_alphabet(),
        )
        kwargs = self._get_init_kwargs()
        kwargs["seqs_data"] = aligned_seqs_data
        kwargs["metadata"] = self._metadata_for(with_metadata, aligned_seqs_data)
        kwargs.pop("annotation_db", None)
        kwargs.pop("slice_record", None)
        return self.__class__(**kwargs)

    def _omit_gap_pos_single(
        self,
        gap_index: int,
        missing_index: int | None,
        allowed_num: int,
    ) -> npt.NDArray[numpy.bool]:
        # for motif_length == 1
        indices = numpy.empty(len(self), dtype=bool)
        for i, col in enumerate(self.array_seqs.T):
            indices[i] = _gap_ok_vector_single(
                col,
                gap_index,
                missing_index,
                allowed_num,
            )
        return indices

    def _omit_gap_pos_multi(
        self,
        gap_index: int,
        missing_index: int | None,
        allowed_num: int,
        motif_length: int,
    ) -> npt.NDArray[numpy.bool]:
        # for motif_length > 1
        num_motifs = len(self) // motif_length
        indices = numpy.empty(num_motifs * motif_length, dtype=bool)
        for i in range(0, len(self), motif_length):
            col = self.array_seqs.T[i : i + motif_length].T
            ok = _gap_ok_vector_multi(
                col,
                gap_index,
                missing_index,
                motif_length,
                allowed_num,
            )
            indices[i : i + motif_length] = ok
        return indices

    def omit_gap_pos(
        self,
        allowed_gap_frac: float | None = None,
        motif_length: int = 1,
        *,
        with_metadata: bool = True,
    ) -> Self:
        """Returns new alignment where all cols (motifs) have <= allowed_gap_frac gaps.

        Parameters
        ----------
        allowed_gap_frac
            specifies proportion of gaps is allowed in each column. Set to 0 to
            exclude columns with any gaps, 1 to include all columns. Default is
            None which is equivalent to (num_seqs-1)/num_seqs and leads to
            elimination of columns that are only gaps.
        motif_length
            set's the "column" width, e.g. setting to 3 corresponds to codons.
            A motif that includes a gap at any position is included in the
            counting.
        with_metadata
            if False, the result has no metadata
        """
        alpha = self.moltype.most_degen_alphabet()
        gap_index = alpha.gap_index
        missing_index = alpha.missing_index
        if not gap_index and not missing_index:
            return self._unchanged(with_metadata)
        gap_index = cast("int", gap_index)
        allowed_num = (
            self.num_seqs - 1
            if allowed_gap_frac is None
            else int(numpy.floor(self.num_seqs * allowed_gap_frac))
        )

        # we are assuming gap and missing data have same value on other strand
        positions = self.array_positions
        if motif_length == 1:
            indices = self._omit_gap_pos_single(gap_index, missing_index, allowed_num)
        else:
            positions = positions[: motif_length * (len(positions) // motif_length)]
            indices = self._omit_gap_pos_multi(
                gap_index,
                missing_index,
                allowed_num,
                motif_length,
            )
        selected = positions[indices, :].T

        aligned_seqs_data = self._seqs_data.from_names_and_array(
            names=self._name_map.values(),
            data=selected,
            alphabet=alpha,
        )
        kwargs = self._get_init_kwargs()
        kwargs["seqs_data"] = aligned_seqs_data
        kwargs["metadata"] = self._metadata_for(with_metadata, aligned_seqs_data)
        # slice record now needs to be reset since we likely have disjoint positions
        kwargs.pop("slice_record", None)
        return self.__class__(**kwargs)

    def sample(
        self,
        *,
        n: int | None = None,
        with_replacement: bool = False,
        motif_length: int = 1,
        randint: Callable[
            [int, int | None, int | None], NumpyIntArrayType
        ] = numpy.random.randint,
        permutation: Callable[[int], NumpyIntArrayType] = numpy.random.permutation,
        with_metadata: bool = True,
    ) -> Self:
        """Returns random sample of positions from self, e.g. to bootstrap.

        Parameters
        ----------
        n
            number of positions to sample. If None, all positions are sampled.
        with_replacement
            if True, samples with replacement.
        motif_length
            number of positions to sample as a single motif.
        randint
            random number generator, default is numpy.randint
        permutation
            function to generate a random permutation of positions, default is
            numpy.permutation
        with_metadata
            if False, the result has no metadata

        Notes
        -----
        By default (resampling all positions without replacement), generates
        a permutation of the positions of the alignment.

        Setting with_replacement to True and otherwise leaving parameters as
        defaults generates a standard bootstrap resampling of the alignment.
        """
        # refactor: type hint for randint, permutation
        # refactor: array   # noqa: ERA001, RUF100
        #  Given array_pos property, it will be efficient to generate random
        # indices and use numpy.take() using that. In the case of motif_length
        # != 1, the total number of positions is just len(self) // motif_length.
        # Having produced that, those indices can be scaled back up, or the
        # numpy array reshaped.

        population_size = len(self) // motif_length
        if not with_replacement and n and n > population_size:
            msg = f"cannot sample without replacement when {n=} > {population_size=}"
            raise ValueError(msg)

        n = n or population_size

        if with_replacement:
            locations = randint(0, population_size, n)
        else:
            locations = permutation(population_size)[:n]

        if motif_length == 1:
            positions = locations
        else:
            positions = numpy.empty(n * motif_length, dtype=int)
            for i, loc in enumerate(locations):
                positions[i * motif_length : (i + 1) * motif_length] = range(
                    loc * motif_length,
                    (loc + 1) * motif_length,
                )

        return self.take_positions(positions, with_metadata=with_metadata)

    def quick_tree(
        self,
        calc: str = "pdist",
        drop_invalid: bool = False,
        parallel: bool = False,
        use_hook: str | None = None,
        **kwargs: bool,
    ) -> PhyloNode:
        """Returns a phylogenetic tree.

        Parameters
        ----------
        calc
            name of a pairwise distance calculator (case insensitive), one of
            'pdist', 'jc69', 'tn93', 'hamming', 'paralinear', 'logdet'.
        drop_invalid
            If True, sequences for which a pairwise distance could not be
            calculated are excluded. If False, an ArithmeticError is raised if
            a distance could not be computed on observed data.
        parallel
            parallel execution of distance calculations
        use_hook
            name of a third-party package that implements the quick_tree
            hook. If not specified, defaults to the first available hook or
            the cogent3 quick_tree() app. To force default, set
            use_hook="cogent3".
        kwargs
            passed to the distance calculator, e.g. use_tk_adjustment for
            'logdet'.

        Returns
        -------
        a phylogenetic tree
        """
        dm = self.distance_matrix(
            calc=calc,
            drop_invalid=drop_invalid,
            parallel=parallel,
            **kwargs,
        )
        return dm.quick_tree(use_hook=use_hook)

    def get_projected_feature(
        self, *, seqid: str, feature: Feature[Alignment]
    ) -> Feature[c3_sequence.Sequence]:
        """returns an alignment feature projected onto the seqid sequence

        Parameters
        ----------
        seqid
            name of the sequence to project the feature onto
        feature
            a Feature, bound to self, that will be projected

        Returns
        -------
        a new Feature bound to seqid

        Notes
        -----
        The alignment coordinates of feature are converted into the seqid
        sequence coordinates and the object is bound to that sequence.

        The feature is added to the annotation_db.
        """
        target_aligned = self.seqs[seqid]
        if feature.parent is not self:
            msg = "Feature does not belong to this alignment"
            raise ValueError(msg)
        result = feature.remapped_to(target_aligned.seq, target_aligned.map)
        # property ensures db is created
        self.annotation_db.add_feature(**feature.to_dict())
        return result

    def get_projected_features(
        self, *, seqid: str, **kwargs: Any
    ) -> list[Feature[c3_sequence.Sequence]]:
        """projects all features from other sequences onto seqid"""
        annots: list[Feature[Alignment]] = []
        for name in self.names:
            if name == seqid:
                continue
            annots.extend(list(self.get_features(seqid=name, **kwargs)))
        return [self.get_projected_feature(seqid=seqid, feature=a) for a in annots]

    def get_drawables(
        self,
        *,
        biotype: str | tuple[str, ...] | list[str] | set[str] | None = None,
    ) -> dict[str, list[Shape]]:
        """returns a dict of drawables, keyed by type

        Parameters
        ----------
        biotype
            passed to get_features(biotype). Can be a single biotype or
            series. Only features matching this will be included.
        """
        result: defaultdict[str, list[Shape]] = defaultdict(list)
        for f in self.get_features(biotype=biotype, allow_partial=True):
            result[f.biotype].append(f.get_drawable())
        return result

    def get_drawable(
        self,
        *,
        biotype: str | tuple[str, ...] | list[str] | set[str] | None = None,
        width: float = 600,
        vertical: int = False,
        title: str | None = None,
    ) -> Drawable | None:
        """make a figure from sequence features

        Parameters
        ----------
        biotype
            passed to get_features(biotype). Can be a single biotype or
            series. Only features matching this will be included.
        width
            width in pixels
        vertical
            rotates the drawable
        title
            title for the plot

        Returns
        -------
        a Drawable instance
        """
        # TODO gah I think this needs to be modified to make row-blocks
        # for each sequence in the alignment, or are we displaying the
        # sequence name in the feature label?
        from cogent3.draw.drawable import Drawable, stack_shapes

        drawables = self.get_drawables(biotype=biotype)
        if not drawables:
            return None

        annotes, top = stack_shapes(drawables)
        height = max((top / len(self)) * width, 300)
        xaxis: dict[str, Any] = {
            "range": [0, len(self)],
            "zeroline": False,
            "showline": True,
        }
        yaxis: dict[str, Any] = {
            "range": [0, top],
            "visible": False,
            "zeroline": True,
            "showline": True,
        }

        if vertical:
            all_traces = [t.T.as_trace() for t in annotes]
            width, height = height, width
            xaxis, yaxis = yaxis, xaxis
        else:
            all_traces = [t.as_trace() for t in annotes]

        drawer = Drawable(title=title, traces=all_traces, width=width, height=height)
        drawer.layout.update(xaxis=xaxis, yaxis=yaxis)
        return drawer

    def seqlogo(
        self,
        width: float = 700,
        height: float = 100,
        wrap: int | None = None,
        vspace: float = 0.005,
        colours: dict[str, str] | None = None,
    ) -> Drawable | None:
        """returns Drawable sequence logo using mutual information

        Parameters
        ----------
        width, height
            plot dimensions in pixels
        wrap
            number of alignment columns per row
        vspace
            vertical separation between rows, as a proportion of total plot
        colours
            mapping of characters to colours. If note provided, defaults to
            custom for everything ecept protein, which uses protein moltype
            colours.

        Notes
        -----
        Computes MI based on log2 and includes the gap state, so the maximum
        possible value is -log2(1/num_states)
        """
        assert 0 <= vspace <= 1, "vertical space must be in range 0, 1"
        freqs = self.counts_per_pos(allow_gap=True).to_freq_array()
        if colours is None and "protein" in self.moltype.label:
            colours = self.moltype._colors

        return freqs.logo(
            width=width,
            height=height,
            wrap=wrap,
            vspace=vspace,
            colours=colours,
        )

    def coevolution(
        self,
        stat: str = "nmi",
        segments: list[tuple[int, int]] | None = None,
        drawable: str | None = None,
        show_progress: bool | Progress | dict[str, Any] = False,  # type: ignore[type-arg]
        parallel: bool = False,
        par_kw: dict[str, Any] | None = None,
    ) -> DictArray:
        """performs pairwise coevolution measurement

        Parameters
        ----------
        stat
            coevolution metric, defaults to 'nmi' (Normalized Mutual
            Information). Valid choices are 'rmi' (Resampled Mutual Information)
            and 'mi', mutual information.
        segments
            coordinates of the form [(start, end), ...] where all possible
            pairs of alignment positions within and between segments are
            examined.
        drawable
            Result object is capable of plotting data specified type. str value
            must be one of plot type 'box', 'heatmap', 'violin'.
        show_progress
            shows a progress bar.
        parallel
            run in parallel using numba thread-level parallelism (prange).
        par_kw
            ``max_workers`` sets the number of numba threads.
            ``use_mpi=True`` raises ``NotImplementedError``.
            Other keys are silently ignored.

        Returns
        -------
        DictArray of results with lower-triangular values. Upper triangular
        elements and estimates that could not be computed for numerical reasons
        are set as nan
        """
        from cogent3.draw.drawable import AnnotatedDrawable, Drawable
        from cogent3.evolve import coevolution as coevo
        from cogent3.util.union_dict import UnionDict

        # refactor: design   # noqa: ERA001, RUF100
        # These graphical representations of matrices should be separate functions
        # in the drawing submodule somewhere
        stat = stat.lower()
        range_segments = [range(*segment) for segment in segments] if segments else None

        result = coevo.coevolution_matrix(
            alignment=self,
            stat=stat,
            positions=range_segments,
            show_progress=show_progress,
            parallel=parallel,
            par_kw=par_kw,
        )
        if drawable is None:
            return result

        trace_name = pathlib.Path(self.source).name if self.source else None
        if drawable in ("box", "violin"):
            trace = UnionDict(
                type=drawable,
                y=result.array.flatten(),
                showlegend=False,
                name="",
            )
            draw = Drawable(
                width=500,
                height=500,
                title=trace_name,
                ytitle=stat.upper(),
            )
            draw.add_trace(trace)
            result = draw.bound_to(result)
        elif drawable:
            axis_title = "Alignment Position"
            axis_args = {
                "showticklabels": True,
                "mirror": True,
                "showgrid": False,
                "showline": True,
                "zeroline": False,
            }
            height = 500
            width = height
            draw = Drawable(
                width=width,
                height=height,
                xtitle=axis_title,
                ytitle=axis_title,
                title=trace_name,
            )

            trace = UnionDict(
                type="heatmap",
                z=result.array,
                colorbar={"title": {"text": stat.upper(), "font": {"size": 16}}},
            )
            draw.add_trace(trace)
            draw.layout.xaxis.update(axis_args)
            draw.layout.yaxis.update(axis_args)

            try:
                bottom = self.get_drawable()
                left = self.get_drawable(vertical=True)
            except AttributeError:
                bottom = None
                left = None

            if bottom and drawable != "box":
                xlim = 1.2
                draw.layout.width = height * xlim
                layout: dict[str, dict[str, float]] = {"legend": {"x": xlim, "y": 1}}
                draw = AnnotatedDrawable(
                    draw,
                    left_track=left,
                    bottom_track=bottom,
                    xtitle=axis_title,
                    ytitle=axis_title,
                    xrange=[0, len(self)],
                    yrange=[0, len(self)],
                    layout=layout,
                )

            result = draw.bound_to(result)

        return result

    def information_plot(
        self,
        width: int | None = None,
        height: int | None = None,
        window: int | None = None,
        stat: str = "median",
        include_gap: bool = True,
    ) -> Drawable | AnnotatedDrawable:
        """plot information per position

        Parameters
        ----------
        width
            figure width in pixels
        height
            figure height in pixels
        window
            used for smoothing line, defaults to sqrt(length)
        stat
            'mean' or 'median, used as the summary statistic for each window
        include_gap
            whether to include gap counts, shown on right y-axis
        """
        from cogent3.draw.drawable import AnnotatedDrawable, Drawable

        # refactor: design   # noqa: ERA001, RUF100
        # These graphical representations of matrices should be separate functions
        # in the drawing submodule somewhere
        window = int(window or numpy.sqrt(len(self)))
        y: NumpyFloatArrayType | list[numpy.floating]
        y = self.entropy_per_pos()
        nan_indices = numpy.isnan(y)
        if nan_indices.sum() == y.shape[0]:  # assuming 1D array
            y.fill(0.0)
        max_entropy: numpy.floating = y[nan_indices == False].max()  # noqa
        y = max_entropy - y  # convert to information
        # now make all nan's 0
        y[nan_indices] = 0
        if stat not in ("mean", "median"):
            msg = 'stat must be either "mean" or "median"'
            raise ValueError(msg)
        calc_stat = numpy.mean if stat == "mean" else numpy.median
        num = len(y) - window
        v = [calc_stat(y[i : i + window]) for i in range(num)]
        x = numpy.arange(num)
        x += window // 2  # shift x-coordinates to middle of window
        trace_line = UnionDict(
            type="scatter",
            x=x,
            y=v,
            mode="lines",
            name=f"smoothed {stat}",
            line={"shape": "spline", "smoothing": 1.3},
        )
        trace_marks = UnionDict(
            type="scatter",
            x=numpy.arange(y.shape[0]),
            y=y,
            mode="markers",
            opacity=0.5,
            name="per position",
        )
        layout = UnionDict(
            title="Information per position",
            width=width,
            height=height,
            showlegend=True,
            yaxis={"range": [0, max(y) * 1.2], "showgrid": False},
            xaxis={
                "showgrid": False,
                "range": [0, len(self)],
                "mirror": True,
                "showline": True,
            },
        )

        traces = [trace_marks, trace_line]
        if include_gap:
            gap_counts = self.count_gaps_per_pos()
            y = [
                calc_stat(cast("NumpyFloatArrayType", gap_counts[i : i + window]))
                for i in range(num)
            ]
            trace_g = UnionDict(
                type="scatter",
                x=x,
                y=y,
                yaxis="y2",
                name="Gaps",
                mode="lines",
                line={"shape": "spline", "smoothing": 1.3},
            )
            traces += [trace_g]
            layout.yaxis2 = {
                "title": "Count",
                "side": "right",
                "overlaying": "y",
                "range": [0, max(cast("Iterable[float]", gap_counts)) * 1.2],
                "showgrid": False,
                "showline": True,
            }

        draw = Drawable(
            title="Information per position",
            xtitle="Position",
            ytitle=f"Information (window={window})",
        )
        draw.traces.extend(traces)
        draw.layout |= layout
        draw.layout.legend = {"x": 1.1, "y": 1}

        try:
            drawable = self.get_drawable()
        except AttributeError:
            drawable = None

        if drawable:
            draw = AnnotatedDrawable(
                draw,
                bottom_track=drawable,
                xtitle="position",
                ytitle=f"Information (window={window})",
                layout=layout,
            )

        return draw

    def apply_scaled_gaps(
        self,
        other: SequenceCollection,
        aa_to_codon: bool = True,
        *,
        with_metadata: bool = True,
    ) -> Self:
        """applies gaps in self to ungapped sequences

        Parameters
        ----------
        other
            ungapped sequences with the same names as self
        aa_to_codon
            if True, self is protein and other is nucleic, otherwise the reverse
        with_metadata
            if False, the result has no metadata. Otherwise it has the
            metadata of self, not of other
        """
        assert set(other.names) == set(self.names), "Names must match"
        if aa_to_codon and not all(
            (not self.moltype.is_nucleic, other.moltype.is_nucleic),
        ):
            msg = "aa_to_codon True requires nucleic moltype destination not {self.moltype.name!r}"
            raise ValueError(
                msg,
            )
        if not aa_to_codon and not all(
            (self.moltype.is_nucleic, not other.moltype.is_nucleic),
        ):
            msg = f"aa_to_codon False requires protein moltype destination not {other.moltype.name!r}"
            raise ValueError(
                msg,
            )

        assert aa_to_codon is not None
        gaps: dict[str, NumpyIntArrayType] = {}
        seqs: dict[str, NumpyIntArrayType] = {}
        scale = 3 if aa_to_codon else 1 / 3

        for seq in self.seqs:
            parent_name = self._name_map[seq.name]
            gaps[parent_name] = seq.map.scaled(scale).array
            ungapped = numpy.array(other.seqs[seq.name])
            seqs[parent_name] = ungapped
            seq_len = self._seqs_data.get_seq_length(parent_name)
            if len(ungapped) != int(seq_len * scale):
                msg = f"Destination sequence for {seq.name!r} != {scale:.2f} x {seq_len} sequence"
                raise ValueError(
                    msg,
                )

        seq_data = self._seqs_data.from_seqs_and_gaps(
            seqs=seqs,
            gaps=gaps,
            alphabet=other.moltype.most_degen_alphabet(),
        )
        init_args = self._get_init_kwargs()
        init_args.pop("slice_record")  # slice is realised
        init_args["moltype"] = other.moltype
        init_args["seqs_data"] = seq_data
        init_args["metadata"] = self._metadata_for(with_metadata, seq_data)
        init_args["annotation_db"] = (
            other.annotation_db if other.has_annotation_db() else None
        )
        return self.__class__(**init_args)

    def copy(self, copy_annotations: bool = False) -> Self:
        """creates new instance, only mutable attributes are copied"""
        kwargs = self._get_init_kwargs()
        if copy_annotations:
            kwargs["annotation_db"] = copy.deepcopy(self._annotation_db)
        return self.__class__(**kwargs)

    def deepcopy(self, *, with_metadata: bool = True, **kwargs: Any) -> Self:
        """returns deep copy of self

        Parameters
        ----------
        with_metadata
            if False, the result has no metadata

        Notes
        -----
        Reduced to sliced sequences in self, kwargs are ignored.
        Annotation db is not copied if the alignment has been sliced.
        """
        import copy

        kwargs = self._get_init_kwargs()
        kwargs.pop("seqs_data")
        kwargs["annotation_db"] = (
            None
            if len(self) != self._seqs_data.align_len
            else copy.deepcopy(self._annotation_db)
        )
        new_seqs_data_dict = {
            n: self._seqs_data.get_gapped_seq_array(
                seqid=n,
                start=self._slice_record.plus_start,
                stop=self._slice_record.plus_stop,
                step=self._slice_record.plus_step,
            )
            for n in self._name_map.values()
        }
        new_seqs_data = self._seqs_data.from_seqs(
            data=new_seqs_data_dict,
            alphabet=self.moltype.most_degen_alphabet(),
        )
        kwargs["seqs_data"] = new_seqs_data
        kwargs["metadata"] = self._metadata_for(with_metadata, new_seqs_data)
        kwargs["slice_record"] = (
            SliceRecord(parent_len=new_seqs_data.align_len, step=-1)
            if self._slice_record.is_reversed
            else None
        )
        return self.__class__(**kwargs)

    def with_masked_annotations(
        self,
        biotypes: PySeq[str],
        mask_char: str = "?",
        shadow: bool = False,
        seqid: str | None = None,
        *,
        with_metadata: bool = True,
        strict_masking: bool = False,
    ) -> Self:
        """returns an alignment with regions replaced by mask_char

        Parameters
        ----------
        biotypes
            annotation type(s)
        mask_char
            must be a character valid for the moltype. The default value is
            the most ambiguous character, eg. '?' for DNA
        shadow
            If True, masks everything but the biotypes
        seqid
            name of sequence to mask, defaults to all
        with_metadata
            if False, the result has no metadata
        strict_masking
            if True, masking is applied even if the sequence has none of the
            biotypes, so with shadow=True it is entirely masked. If False,
            such a sequence is returned unchanged.
        """
        # by doing numpy.array(seq), this method applies the slice_record
        # and modifies the underlying sequence data. We therefore split
        # gapped sequences into their gaps and seq components and discard
        # the current slice_record.
        gaps: dict[str, NumpyIntArrayType] = {}
        ungapped: dict[str, NumpyIntArrayType] = {}
        for seq in self.seqs:
            parent_name = self._name_map[seq.name]
            gaps[parent_name] = seq.map.array
            if seqid is None or seq.name == seqid:
                ungapped[parent_name] = numpy.array(
                    seq.seq.with_masked_annotations(
                        biotypes, mask_char, shadow, strict_masking=strict_masking
                    ),
                )
            else:
                ungapped[parent_name] = numpy.array(seq.seq)

        seq_data = self._seqs_data.from_seqs_and_gaps(
            seqs=ungapped,
            gaps=gaps,
            alphabet=self.moltype.most_degen_alphabet(),
        )
        init = self._get_init_kwargs()
        init["seqs_data"] = seq_data
        init["metadata"] = self._metadata_for(with_metadata, seq_data)
        # we have to drop the slice record since we have changed the data
        init["slice_record"] = None
        return self.__class__(**init)


def make_gap_filter(
    template: Aligned, gap_fraction: float, gap_run: int
) -> Callable[[Aligned], bool]:
    """Returns f(seq) -> True if no gap runs and acceptable gap fraction.

    Calculations relative to template.
    gap_run = number of consecutive gaps allowed in either the template or seq
    gap_fraction = fraction of positions that either have a gap in the template
        but not in the seq or in the seq but not in the template
    NOTE: template and seq must both be ArraySequence objects.
    """
    template_gaps = numpy.array(template.gap_vector())

    def result(seq: Aligned) -> bool:
        """Returns True if seq adhers to the gap threshold and gap fraction."""
        seq_gaps = numpy.array(seq.gap_vector())
        # check if gap amount bad
        if sum(seq_gaps != template_gaps) / float(len(seq)) > gap_fraction:
            return False
        # check if gap runs bad
        return not (
            b"\x01" * gap_run
            in numpy.logical_and(seq_gaps, numpy.logical_not(template_gaps))
            .astype(numpy.uint8)
            .tobytes()
            or b"\x01" * gap_run
            in numpy.logical_and(template_gaps, numpy.logical_not(seq_gaps))
            .astype(numpy.uint8)
            .tobytes()
        )

    return result


@numba.njit(cache=True)
def _gap_ok_vector_single(
    data: npt.NDArray[numpy.uint8],
    gap_index: int,
    missing_index: int | None,
    num_allowed: int,
) -> bool:  # pragma: no cover
    """returns indicies for which the number of gaps & missing data is less than or equal to num_allowed"""
    num = 0
    for i in range(len(data)):
        if data[i] == gap_index or (
            missing_index is not None and data[i] == missing_index
        ):
            num += 1

        if num > num_allowed:
            break

    return num <= num_allowed


@numba.njit(cache=True)
def _gap_ok_vector_multi(
    motifs: NumpyIntArrayType,
    gap_index: int,
    missing_index: int | None,
    motif_length: int,
    num_allowed: int,
) -> bool:  # pragma: no cover
    """returns indicies for which the number of gaps & missing data in a vector of motifs is less than or equal to num_allowed"""
    num = 0
    for motif in motifs:
        for j in range(motif_length):
            if motif[j] == gap_index or (
                missing_index is not None and motif[j] == missing_index
            ):
                num += 1
                break

        if num > num_allowed:
            break

    return num <= num_allowed


@numba.jit(cache=True)
def _var_pos_canonical_or_gap(
    arr: NumpyIntArrayType,
    gap_index: int,
    missing_index: int,
) -> npt.NDArray[numpy.bool]:  # pragma: no cover
    """return boolean array indicating columns with more than one value below threshold

    Parameters
    ----------
    arr
        a 2D array with rows being sequences and columns positions
    gap_index
        value of gap state
    missing_index
        value of missing state

    Returns
    ------
    a boolean array
    """
    # relying on consistent ordering of gap as num canonical + 1
    m, n = arr.shape
    result = numpy.zeros(n, dtype=numpy.bool_)
    for pos in numpy.arange(n):
        last = -1
        for seq in numpy.arange(m):
            state = arr[seq, pos]
            if state <= gap_index or state == missing_index:
                if last == -1:
                    last = state
                elif state != last:
                    result[pos] = True
                    break

    return result


@numba.jit(cache=True)
def _var_pos_canonical(
    arr: NumpyIntArrayType,
    gap_index: int,
) -> npt.NDArray[numpy.bool]:  # pragma: no cover
    """return boolean array indicating columns with more than one value below threshold

    Parameters
    ----------
    arr
        a 2D array with rows being sequences and columns positions
    gap_index
        value of gap state

    Returns
    ------
    a boolean array
    """
    # relying on consistent ordering of gap as num canonical + 1
    m, n = arr.shape
    result = numpy.zeros(n, dtype=numpy.bool_)
    for pos in numpy.arange(n):
        last = -1
        for seq in numpy.arange(m):
            state = arr[seq, pos]
            if state < gap_index:
                if last == -1:
                    last = state
                elif state != last:
                    result[pos] = True
                    break

    return result


@numba.jit(cache=True)
def _var_pos_not_gap(
    arr: NumpyIntArrayType,
    gap_index: int,
) -> npt.NDArray[numpy.bool]:  # pragma: no cover
    """return boolean array indicating columns with more than one value below threshold

    Parameters
    ----------
    arr
        a 2D array with rows being sequences and columns positions
    gap_index
        value of gap state

    Returns
    ------
    a boolean array
    """
    m, n = arr.shape
    result = numpy.zeros(n, dtype=numpy.bool_)
    for pos in numpy.arange(n):
        last = -1
        for seq in numpy.arange(m):
            state = arr[seq, pos]
            if state != gap_index:
                if last == -1:
                    last = state
                elif state != last:
                    result[pos] = True
                    break

    return result


class _IndexableSeqs(Generic[TSequenceOrAligned]):
    """container that is created by SequenceCollection and Alignment instances"""

    def __init__(
        self,
        parent: SequenceCollection | Alignment,
        make_seq: Callable[[str], TSequenceOrAligned],
    ) -> None:
        """
        Parameters
        ----------
        parent
            either a SequenceCollection or Alignment instance
        make_seq
            method on the parent that creates the correct object type when given a seqid
        """
        self.parent = parent
        self._make_seq: Callable[[str], TSequenceOrAligned] = make_seq

    def __getitem__(
        self,
        key: str | int | slice,
    ) -> TSequenceOrAligned:
        if isinstance(key, int):
            key = self.parent.names[key]

        if isinstance(key, str):
            return self._make_seq(key)

        msg = f"indexing not supported for {type(key)}, try .take_seqs()"
        raise TypeError(msg)

    def __repr__(self) -> str:
        one_seq = self[self.parent.names[0]]
        return f"({one_seq!r}, + {self.parent.num_seqs - 1} seqs)"

    def __len__(self) -> int:
        return self.parent.num_seqs

    def __iter__(self) -> Iterator[TSequenceOrAligned]:
        for name in self.parent.names:
            yield self._make_seq(name)


class _SeqNamer:
    def __init__(
        self,
        name_func: Callable[[str], str] | None = None,
        base_name: str = "seq",
        start_at: int = 0,
    ) -> None:
        self._base_name = base_name
        self._num = start_at
        self._name_func = name_func

    def __call__(
        self,
        seq: str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned,
        name: str | None = None,
    ) -> str:
        name = name or getattr(seq, "name", name)

        if not name:
            name = f"{self._base_name}_{self._num}"
            self._num += 1
        elif self._name_func:
            name = self._name_func(name)

        return name


def _make_name_seq_mapping(
    data: PySeq[str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned]
    | Mapping[str, str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned]
    | set[str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned]
    | SequenceCollection,
    seq_namer: _SeqNamer,
) -> dict[str, str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned]:
    """returns a dict mapping names to sequences

    Parameters
    ----------
    data
        a dict of {name: seq, ...}, or python sequence of StrORBytesORArrayOrSeq
    seq_namer
        callback that takes the sequence and optionally a name and
        returns a new name
    """
    if isinstance(data, dict):
        return _unique_name_seq_mapping(
            [_named_record(seq_namer, seq, name) for name, seq in data.items()]
        )

    if isinstance(data, (tuple, set)):
        data = list(data)

    if isinstance(data, list):
        if all(isinstance(r, (list, tuple)) and len(r) == 2 for r in data):
            # handle case where we've been given data like
            # for example [[name, seq], ...]
            return _unique_name_seq_mapping(
                [_named_record(seq_namer, seq, name) for name, seq in data]
            )

        return _unique_name_seq_mapping(
            [_named_record(seq_namer, record) for record in data]
        )

    if not isinstance(data, CollectionBase):
        msg = f"_make_name_seq_mapping not implemented for {type(data)}"
        raise NotImplementedError(msg)

    return _unique_name_seq_mapping(
        [_named_record(seq_namer, record) for record in data.seqs]
    )


_NamedRecord = tuple[
    str, str | None, str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned
]


def _named_record(
    seq_namer: _SeqNamer,
    seq: str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned,
    name: str | None = None,
) -> _NamedRecord:
    # the label is None when seq_namer assigns the name automatically
    label = name or getattr(seq, "name", None)
    return seq_namer(seq=seq, name=name), label, seq


def _describe_name_clash(name: str, labels: list[str | None]) -> str:
    named = [repr(label) for label in labels if label]
    noun = "label" if len(named) == 1 else "labels"
    description = f"{name!r} from {noun} {', '.join(named)}"
    if len(named) < len(labels):
        description += " and an automatically assigned name"
    return description


def _unique_name_seq_mapping(
    records: list[_NamedRecord],
) -> dict[str, str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned]:
    labels: defaultdict[str, list[str | None]] = defaultdict(list)
    for name, label, _ in records:
        labels[name].append(label)

    if clashes := [
        _describe_name_clash(name, found)
        for name, found in labels.items()
        if len(found) > 1
    ]:
        msg = f"duplicate sequence names: {'; '.join(clashes)}"
        raise ValueError(msg)

    return {name: seq for name, _, seq in records}


def _seqname_parent_name(
    record: str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned,
    name: str | None = None,
) -> tuple[str, str]:
    if isinstance(record, (c3_sequence.Sequence, Aligned)):
        parent_name, *_ = record.parent_coordinates()
        return name or cast("str", record.name), parent_name or cast("str", name)
    name = cast("str", name)
    return name, name


def make_name_map(
    data: dict[str, str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned],
) -> dict[str, str]:
    """returns a dict mapping names to parent names

    Parameters
    ----------
    data
        a dict of {name: seq, ...}

    Returns
    -------
        a map for every name if any name differs from its parent name,
        otherwise an empty dict
    """
    name_map = dict(
        _seqname_parent_name(record, name=name) for name, record in data.items()
    )
    if all(name == parent_name for name, parent_name in name_map.items()):
        return {}
    return name_map


def merged_db_collection(
    seqs: Mapping[str, str | bytes | NumpyIntArrayType | c3_sequence.Sequence]
    | Iterable[str | bytes | NumpyIntArrayType | c3_sequence.Sequence],
) -> AnnotationDbABC | None:
    """return one AnnotationDb from a collection of sequences

    Parameters
    ----------
    seqs
        iterable list of data

    Returns
    -------
    list of all annotation db's

    Raises
    ------
    TypeError if different classes of AnnotationDb
    """
    if isinstance(seqs, Mapping):
        seqs = cast(
            "Iterable[str | bytes | NumpyIntArrayType | c3_sequence.Sequence]",
            seqs.values(),
        )

    first = None
    merged = None
    for seq in seqs:
        if not isinstance(seq, c3_sequence.Sequence):
            continue

        if not seq.has_annotation_db():
            continue

        db: AnnotationDbABC | None = cast("AnnotationDbABC | None", seq.annotation_db)

        if first is None and db:
            # TODO gah should this be a copy so immutable?
            first = db
            merged = first
            continue

        if first is None or db is None or first is db:
            continue
        first.update(db)
        db.close()

    return cast("AnnotationDbABC | None", merged)


@dataclasses.dataclass
class raw_seq_data:
    seq: bytes | NumpyIntArrayType
    name: str | None = None
    parent_name: str | None = None
    offset: int = 0
    is_reversed: bool = False


def coerce_to_raw_seq_data(
    seq: str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned,
    moltype: c3_moltype.MolType[Any],
    name: str | None = None,
) -> raw_seq_data:
    """aggregates sequence data into a single object

    Parameters
    ----------
    seq
        sequence data, can be a string, bytes, numpy array or Sequence
        instance. The latter is converted to a numpy array.
    moltype
        name of a cogent3 molecular type, or a cogent3 MolType instance
    name
        name of the sequence

    Returns
    -------
        raw_seq_data
    """
    if isinstance(seq, Aligned):
        # convert the Aligned instance
        # into a Sequence instance that includes the gaps
        seq = seq.gapped_seq
    if isinstance(seq, str):
        seq = seq.encode("utf8")

    if isinstance(seq, numpy.ndarray):
        return raw_seq_data(seq=seq, name=name)

    if isinstance(seq, bytes):
        # converts the sequence to a upper case bytes, and applies
        # moltype coercion if needed (e.g. RNA to DNA replaces U with T)
        seq = seq.upper()
        seq = moltype.coerce_to(seq) if moltype.coerce_to else seq
        return raw_seq_data(seq=seq, name=name)

    if isinstance(seq, c3_sequence.Sequence):
        # converts the sequence to a numpy array
        seq = seq.to_moltype(moltype)
        parent_name, start, _, step = seq.parent_coordinates()
        raw_seq = numpy.array(seq)
        return raw_seq_data(
            seq=raw_seq,
            name=name or seq.name,
            parent_name=parent_name,
            offset=start,
            is_reversed=step < 0,
        )

    msg = f"coerce_to_seq_data not implemented for {type(seq)}"
    raise TypeError(msg)


def prep_for_seqs_data(
    data: Mapping[
        str, str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned
    ],
    moltype: c3_moltype.MolType[Any],
    seq_namer: _SeqNamer,
) -> tuple[dict[str, bytes | NumpyIntArrayType], dict[str, int], set[str]]:
    """normalises input data for constructing a SeqsData object

    Parameters
    ----------
    data
        a Mapping[str, str | bytes | NumpyIntArrayType | c3_sequence.Sequence] where the key is the sequence name and
        the value the sequence, or a series of Sequences instances
    moltype
        name of a cogent3 molecular type, or a cogent3 MolType instance
    seq_namer
        callback that takes the sequence name and transforms it to a new name

    Returns
    -------
    seq data as dict[str, bytes | numpy.ndarray], offsets as dict[str, int],
    reversed sequences as set[str], name_map as dict[str, str]
    """
    seqs: dict[str, bytes | NumpyIntArrayType] = {}  # for the (Aligned)SeqsDataABC
    offsets: dict[str, int] = {}  # for the (Aligned)SeqsDataABC
    rvd: set[str] = set()
    for name, seq in data.items():
        name = seq_namer(seq=seq, name=name)
        seq_data = coerce_to_raw_seq_data(seq, moltype, name=name)
        storage_name = cast("str", seq_data.parent_name or seq_data.name)
        if seq_data.offset:
            offsets[storage_name] = seq_data.offset
        seqs[storage_name] = seq_data.seq
        if seq_data.is_reversed:
            rvd.add(storage_name)

    if len(data) != len(seqs):
        msg = "Not all derived names for storage unique"
        raise ValueError(msg)

    return seqs, offsets, rvd


def make_unaligned_storage(
    data: Mapping[
        str, str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned
    ],
    *,
    moltype: MolTypes,
    label_to_name: Callable[[str], str] | None = None,
    offset: dict[str, int] | None = None,
    reversed_seqs: set[str] | None = None,
    storage_backend: str | None = None,
    **kwargs: Any,
) -> SeqsDataABC:
    """makes the unaligned storage instance for a SequenceCollection

    Parameters
    ----------
    data
        {name: seq}
    moltype
        label or instance of a cogent3 MolType
    label_to_name
        callable to convert the original name to a new name
    offset
        {name: offset} where the offset is the start position of the
        sequence in the parent sequence
    reversed_seqs
        set of names that are on the reverse strand of the parent sequence
    storage_backend
        name of a third-party storage driver to provide storage functionality
    kwargs
        additional keyword arguments for the storage driver

    Notes
    -----
    This function is intended for use primarly by make_unaligned_seqs function.
    """
    moltype = c3_moltype.get_moltype(moltype)
    alphabet = moltype.most_degen_alphabet()
    # if we have Sequences, we need to construct the name map before we construct
    # the SeqsData object - however, if a name_map is provided, we assume that it
    # corrects for any naming differences in data and skip this step
    assign_names = _SeqNamer(name_func=label_to_name)
    seqs_data, offs, rvd = prep_for_seqs_data(data, moltype, assign_names)
    offset = offset or {}
    offset = {**offs, **offset}
    # seqs_data keys should be the same as the value of name_map
    # name_map keys correspond to names in the sequence collection
    # name_map values correspond to names in seqs_data
    sd_kwargs: dict[str, Any] = {
        "data": seqs_data,
        "alphabet": alphabet,
        "offset": offset,
        "reversed_seqs": reversed_seqs or rvd,
        **kwargs,
    }
    klass = cast(
        "SeqsDataABC",
        c3_plugin.get_unaligned_storage_driver(storage_backend),
    )
    return klass.from_seqs(**sd_kwargs)


@_info_arg_renamed
def make_unaligned_seqs(
    data: Mapping[str, str | bytes | NumpyIntArrayType]
    | list[str | bytes | NumpyIntArrayType]
    | SeqsDataABC,
    *,
    moltype: MolTypes,
    label_to_name: Callable[[str], str] | None = None,
    metadata: Mapping[str, Any] | None = None,
    source: PathType | None = None,
    annotation_db: AnnotationDbABC | None = None,
    offset: dict[str, int] | None = None,
    name_map: dict[str, str] | None = None,
    is_reversed: bool = False,
    reversed_seqs: set[str] | None = None,
    storage_backend: str | None = None,
    **kwargs: Any,
) -> SequenceCollection:
    """Initialise an unaligned collection of sequences.

    Parameters
    ----------
    data
        sequence data, a SeqsData, a dict {name: seq, ...}, an iterable of sequences
    moltype
        string representation of the moltype, e.g., 'dna', 'protein'.
    label_to_name
        function for converting original names into other names.
    metadata
        values for the collection's metadata. A plain mapping is copied, a
        MetaData is passed to the collection as it is
    source
        origins of this data. Converted to a string and stored as
        metadata["source"], replacing any source in metadata.
    annotation_db
        annotation database to attach to the collection
    offset
        a dict mapping names to annotation offsets
    name_map
        a dict mapping sequence names to "parent" sequence names. The parent
        name will be used for querying a annotation_db.
    is_reversed
        entire collection has been reverse complemented
    reversed_seqs
        set of names that are on the reverse strand of the parent sequence
    storage_backend
        name of the storage backend to use for the SeqsData object, defaults to
        cogent3 builtin.
    kwargs
        keyword arguments for the storage driver

    Notes
    -----
    If no annotation_db is provided, but the sequences are annotated, an
    annotation_db is created by merging any annotation db's found in the sequences.
    If the sequences are annotated AND an annotation_db is provided, only the
    annotation_db is used.
    """
    # refactor: design   # noqa: ERA001, RUF100
    # rename offset to offsets as it could track potentially multiple offsets

    if isinstance(data, SeqsDataABC):
        moltype = c3_moltype.get_moltype(moltype)
        if not moltype.is_compatible_alphabet(data.alphabet):
            msg = f"Provided moltype: {moltype} is not compatible with SeqsData alphabet {data.alphabet}"
            raise ValueError(
                msg,
            )

        # we cannot set offset when creating from an SeqsData
        if offset:
            msg = f"Setting offset is not supported for {data=}"
            raise ValueError(msg)

        seqs = SequenceCollection(
            seqs_data=data,
            moltype=moltype,
            metadata=metadata,
            annotation_db=annotation_db,
            name_map=name_map,
            is_reversed=is_reversed,
        )
        if label_to_name:
            seqs = seqs.renamed_seqs(label_to_name)
        if source := _source_to_set(source, metadata):
            seqs.source = source
        return seqs

    if len(data) == 0:
        msg = "data must be at least one sequence."
        raise ValueError(msg)

    annotation_db = annotation_db or merged_db_collection(data)
    assign_names = _SeqNamer(name_func=label_to_name)
    named_seqs = _make_name_seq_mapping(data, assign_names)
    if name_map is None:
        name_map = make_name_map(named_seqs) or None

    seqs_data = make_unaligned_storage(
        named_seqs,
        moltype=moltype,
        offset=offset,
        reversed_seqs=reversed_seqs,
        storage_backend=storage_backend,
        **kwargs,
    )
    # as they were handled in this function, we do not pass on:
    # offset
    # label_to_name
    # reversed_seqs
    # storage_backend

    return make_unaligned_seqs(
        seqs_data,
        moltype=moltype,
        metadata=metadata,
        source=source,
        annotation_db=annotation_db,
        name_map=name_map,
        is_reversed=is_reversed,
    )


@register_deserialiser(
    get_object_provenance(SequenceCollection),
    "cogent3.core.alignment.SequenceCollection",
)
def deserialise_sequence_collection(
    data: dict[str, str | dict[str, str]],
) -> SequenceCollection:
    """deserialise SequenceCollection"""
    if "init_args" not in data:
        return deserialise_old_to_new_type_seqcoll(data)

    return SequenceCollection.from_rich_dict(data)


def deserialise_old_to_new_type_seqcoll(
    data: dict[str, Any],
) -> SequenceCollection:
    """deserialise old type SequenceCollection as a new type collection"""
    moltype_name: MolTypes = data["moltype"]
    moltype_name = "text" if moltype_name == "bytes" else moltype_name
    info_data = _legacy_info_to_metadata(data["info"])
    source = info_data.pop("source", None)
    seq_data = {
        seqid: record["seq"]["init_args"]["seq"]
        for seqid, record in data["seqs"].items()
    }
    return make_unaligned_seqs(
        seq_data, moltype=moltype_name, metadata=info_data, source=_known_source(source)
    )


def make_aligned_storage(
    data: Mapping[
        str, str | bytes | NumpyIntArrayType | c3_sequence.Sequence | Aligned
    ],
    *,
    moltype: MolTypes,
    label_to_name: Callable[[str], str] | None = None,
    offset: dict[str, int] | None = None,
    reversed_seqs: set[str] | None = None,
    storage_backend: str | None = None,
    **kwargs: Any,
) -> AlignedSeqsDataABC:
    """makes the aligned storage instance for Alignment class

    Parameters
    ----------
    data
        {seq name: sequence, ...}
    moltype
        label for looking up the molecular type
    label_to_name
        renamer function
    offset
        mapping of {name: annotation offset}
    reversed_seqs
        name of sequences that are reverse complemented relative to their
        parent
    storage_backend
        name of a third-party storage driver to provide storage functionality
    kwargs
        additional keyword arguments for the storage driver

    Notes
    -----
    This function is intended for use primarly by make_aligned_seqs function.
    """
    assign_names = _SeqNamer(name_func=label_to_name)
    moltype = c3_moltype.get_moltype(moltype)
    alphabet = moltype.most_degen_alphabet()
    seqs_data, offs, rvd = prep_for_seqs_data(data, moltype, assign_names)
    asd_kwargs: dict[str, Any] = {
        "alphabet": alphabet,
        "offset": offset or offs,
        "reversed_seqs": reversed_seqs or rvd,
        "data": seqs_data,
        **kwargs,
    }
    # plugin module is private only to exclude users, not developers
    klass = c3_plugin.get_aligned_storage_driver(storage_backend)
    return klass.from_seqs(**asd_kwargs)


@_info_arg_renamed
def make_aligned_seqs(
    data: Mapping[str, str | bytes | NumpyIntArrayType]
    | list[str | bytes | NumpyIntArrayType]
    | AlignedSeqsDataABC,
    *,
    moltype: MolTypes,
    label_to_name: Callable[[str], str] | None = None,
    metadata: Mapping[str, Any] | None = None,
    source: PathType | None = None,
    annotation_db: AnnotationDbABC | None = None,
    offset: dict[str, int] | None = None,
    name_map: dict[str, str] | None = None,
    is_reversed: bool | None = None,
    reversed_seqs: set[str] | None = None,
    storage_backend: str | None = None,
    **kwargs: Any,
) -> Alignment:
    """Initialise an aligned collection of sequences.

    Parameters
    ----------
    data
        sequence data, a AlignedSeqsData, a dict {name: seq, ...}, an iterable of sequences
    moltype
        string representation of the moltype, e.g., 'dna', 'protein'.
    label_to_name
        function for converting original names into other names.
    metadata
        values for the collection's metadata. A plain mapping is copied, a
        MetaData is passed to the collection as it is
    source
        origins of this data. Converted to a string and stored as
        metadata["source"], replacing any source in metadata.
    annotation_db
        annotation database to attach to the collection
    offset
        a dict mapping names to annotation offsets
    name_map
        a dict mapping sequence names to "parent" sequence names. The parent
        name will be used for querying a annotation_db.
    is_reversed
        entire collection has been reverse complemented
    reversed_seqs
        set of names that are on the reverse strand of the parent sequence
    storage_backend
        name of the storage backend to use for the SeqsData object, defaults to
        cogent3 builtin.
    kwargs
        keyword arguments for the AlignedSeqsData constructor

    Notes
    -----
    If no annotation_db is provided, but the sequences are annotated, an
    annotation_db is created by merging any annotation db's found in the sequences.
    If the sequences are annotated AND an annotation_db is provided, only the
    annotation_db is used.
    """
    if isinstance(data, AlignedSeqsDataABC):
        moltype = c3_moltype.get_moltype(moltype)
        if not moltype.is_compatible_alphabet(data.alphabet):
            msg = f"Provided moltype: {moltype.label} is not compatible with AlignedSeqsData"
            raise ValueError(
                msg,
                f" alphabet: {data.alphabet}",
            )

        # we cannot set offset when creating from an AlignedSeqsData
        if offset:
            msg = f"Setting offset is not supported for {data=}"
            raise ValueError(msg)

        sr = SliceRecord(parent_len=data.align_len, step=-1) if is_reversed else None
        aln = Alignment(
            seqs_data=data,
            moltype=moltype,
            metadata=metadata,
            annotation_db=annotation_db,
            name_map=name_map,
            slice_record=sr,
        )
        if label_to_name:
            aln = aln.renamed_seqs(label_to_name)
        if source := _source_to_set(source, metadata):
            aln.source = source
        return aln

    if len(data) == 0:
        msg = "data must be at least one sequence."
        raise ValueError(msg)

    moltype = c3_moltype.get_moltype(moltype)
    annotation_db = cast(
        "AnnotationDbABC",
        kwargs.pop("annotation_db", annotation_db)
        or merged_db_collection(
            data,
        ),
    )

    # if we have Sequences, we need to construct the name map before we construct
    # the AlignedSeqsData object - however, if a name_map is provided, we assume that it
    # corrects for any naming differences in data and skip this step
    assign_names = _SeqNamer(name_func=label_to_name)
    named_seqs = _make_name_seq_mapping(data, assign_names)
    if name_map is None:
        name_map = make_name_map(named_seqs) or None

    seqs_data = make_aligned_storage(
        named_seqs,
        moltype=moltype,
        offset=offset,
        reversed_seqs=reversed_seqs,
        storage_backend=storage_backend,
        **kwargs,
    )
    # as they were handled in this function, we do not pass on:
    # offset
    # label_to_name
    # reversed_seqs
    # storage_backend
    return make_aligned_seqs(
        seqs_data,
        moltype=moltype,
        metadata=metadata,
        annotation_db=annotation_db,
        source=source,
        name_map=name_map,
        is_reversed=is_reversed,
    )


@register_deserialiser(
    get_object_provenance(Alignment),
    "cogent3.core.alignment.Alignment",
    "cogent3.core.c3_alignment.Alignment",
)
def deserialise_alignment(data: dict[str, str | dict[str, str]]) -> Alignment:
    if "init_args" not in data:
        # old type Alignment class
        return deserialise_alignment_to_new_type_alignment(data)
    return Alignment.from_rich_dict(data)


@register_deserialiser("cogent3.core.alignment.ArrayAlignment")
def deserialise_array_align_to_new_type_alignment(
    data: dict[str, Any],
) -> Alignment:
    """deserialise old type ArrayAlignment as a new type alignment."""
    moltype_name: MolTypes = data["moltype"]
    moltype_name = "text" if moltype_name == "bytes" else moltype_name
    info_data = _legacy_info_to_metadata(data["info"])
    source = info_data.pop("source", None)

    seq_data: dict[str, str | bytes | NumpyIntArrayType] = {}
    for seqid, record in data["seqs"].items():
        if isinstance(record["seq"], str):
            seq = record["seq"]
        else:
            seq = record["seq"]["init_args"]["seq"]

        seq_data[seqid] = seq

    return make_aligned_seqs(
        seq_data, moltype=moltype_name, metadata=info_data, source=_known_source(source)
    )


def deserialise_alignment_to_new_type_alignment(
    data: dict[str, Any],
) -> Alignment:
    """deserialise old type Alignment as a new type alignment"""
    from cogent3 import get_moltype
    from cogent3.core.location import deserialise_indelmap

    moltype_name: MolTypes = data["moltype"]
    mt = get_moltype(moltype_name)
    alpha = mt.most_degen_alphabet()
    info_data = _legacy_info_to_metadata(data["info"])
    source = info_data.pop("source", None)

    seqs: dict[str, NumpyIntArrayType] = {}
    gaps: dict[str, NumpyIntArrayType] = {}
    for name, record in data["seqs"].items():
        seq_data = record["seq_init"]
        minit = record["map_init"]
        imap = deserialise_indelmap(minit)
        raw_seq = seq_data["seq"]["init_args"]["seq"]
        seqs[name] = raw_seq
        gaps[name] = imap.array

    asd = AlignedSeqsData.from_seqs_and_gaps(seqs=seqs, gaps=gaps, alphabet=alpha)
    return make_aligned_seqs(
        asd, moltype=moltype_name, metadata=info_data, source=_known_source(source)
    )
