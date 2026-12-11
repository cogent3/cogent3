import contextlib
import json
import os
import pickle
import typing
import zipfile
from enum import Enum
from functools import singledispatch
from gzip import compress as gzip_compress
from gzip import decompress as gzip_decompress
from pathlib import Path

import numpy
from scinexus.composable import (
    ComposableApp,
    LoaderApp,
    NotCompleted,
    WriterApp,
    define_app,
)
from scinexus.data_store import (
    READONLY,
    DataMember,
    DataStoreABC,
    DataStoreDirectory,
    Mode,
    ReadOnlyDataStoreZipped,
    get_unique_id,
    load_record_from_json,
    make_record_for_json,
)
from scinexus.deserialise import deserialise_object
from scinexus.io_util import get_format_suffixes
from scinexus.sqlite_data_store import DataStoreSqlite

import cogent3
from cogent3.core import moltype as c3_moltype
from cogent3.core.metadata import MetaData
from cogent3.core.profile import (
    make_motif_counts_from_tabular,
    make_motif_freqs_from_tabular,
    make_pssm_from_tabular,
)
from cogent3.evolve.fast_distance import DistanceMatrix
from cogent3.format.sequence import warn_if_metadata_unsaved

from ._citations import cite_cogent3

_MEMORY = ":memory:"
from .typing import (
    AlignedSeqsType,
    IdentifierType,
    SeqsCollectionType,
    SerialisableType,
    TabularType,
    UnalignedSeqsType,
)

if typing.TYPE_CHECKING:  # pragma: no cover
    from cogent3.parse.sequence import SequenceParserBase

_datastore_reader_map = {}

MolTypes = c3_moltype.MolTypeLiteral | c3_moltype.MolType


class register_datastore_reader:
    """
    registration decorator for read only data store classes

    The registration key must be a string that of the file format suffix
    (more than one suffix can be registered at a time).

    Parameters
    ----------
    args: str or sequence of str
        must be unique, a preceding '.' will be added if not already present
    """

    def __init__(self, *args: typing.Any) -> None:
        args = list(args)
        for i, suffix in enumerate(args):
            if suffix is None:
                assert suffix not in _datastore_reader_map, (
                    f"{suffix!r} already in {list(_datastore_reader_map)}"
                )
                continue

            if not isinstance(suffix, str):
                msg = f"{suffix!r} is not a string"
                raise TypeError(msg)

            if suffix.strip() == suffix and not suffix:
                msg = "cannot have white-space suffix"
                raise ValueError(msg)

            suffix = suffix.strip()
            if suffix:
                suffix = suffix if suffix[0] == "." else f".{suffix}"

            assert suffix not in _datastore_reader_map, (
                f"{suffix!r} already in {list(_datastore_reader_map)}"
            )
            args[i] = suffix

        self._type_str = tuple(args)

    def __call__(self, func):
        for type_str in self._type_str:
            _datastore_reader_map[type_str] = func
        return func


# register the main readers
register_datastore_reader("zip")(ReadOnlyDataStoreZipped)
register_datastore_reader(None)(DataStoreDirectory)
register_datastore_reader("sqlitedb")(DataStoreSqlite)


def open_data_store(
    base_path: str | Path,
    suffix: str | None = None,
    limit: int | None = None,
    mode: str | Mode = READONLY,
    **kwargs: typing.Any,
) -> DataStoreABC:
    """returns DataStore instance of a type specified by the path suffix

    Parameters
    ----------
    base_path
        path to directory or db
    suffix
        suffix of filenames
    limit
        the number of matches to return
    mode
        opening mode, either r, w, a as per file opening modes
    """
    mode = Mode(mode)
    if not isinstance(suffix, str | type(None)):
        msg = f"suffix {type(suffix)} not one of string or None"
        raise ValueError(msg)

    kwargs = {"limit": limit, "mode": mode, "suffix": suffix, **kwargs}
    base_path = Path(base_path)
    base_path = (
        base_path if base_path.name == ":memory:" else base_path.expanduser().absolute()
    )
    if base_path.is_dir():
        ds_suffix = None
    elif base_path.suffix == ".sqlitedb" or base_path.name == _MEMORY:
        ds_suffix = ".sqlitedb"
        kwargs.pop("suffix")
    elif zipfile.is_zipfile(base_path):
        ds_suffix = ".zip"
    elif base_path.suffix:
        ds_suffix = base_path.suffix
    else:
        # triggered when mode="w"
        ds_suffix = None

    if base_path.name == _MEMORY and mode is READONLY:
        msg = "in memory readonly sqlitedb"
        raise NotImplementedError(msg)

    if ds_suffix is None and suffix is None:
        msg = "a suffix is required if using a directory data store"
        raise ValueError(msg)

    klass = _datastore_reader_map[ds_suffix]

    return klass(base_path, **kwargs)


@define_app(skip_not_completed=False)
def pickle_it(data: typing.Any) -> bytes:
    """Serialises data using pickle."""
    return pickle.dumps(data)


@define_app(skip_not_completed=False)
def unpickle_it(data: bytes) -> typing.Any:
    "Deserialises pickle data."
    return pickle.loads(data)


class compress(ComposableApp, skip_not_completed=False):
    """Compresses bytes data."""

    def __init__(self, compressor: callable = gzip_compress) -> None:
        """
        Parameters
        ----------
        compressor
            function for compressing bytes data, defaults to gzip
        """
        self.compressor = compressor

    def main(self, data: bytes) -> bytes:
        return self.compressor(data)


class decompress(ComposableApp, skip_not_completed=False):
    """Decompresses data."""

    def __init__(self, decompressor: callable = gzip_decompress) -> None:
        """
        Parameters
        ----------
        decompressor
            a function for decompression, defaults to the gzip decompress
            function
        """
        self.decompressor = decompressor

    def main(self, data: bytes) -> bytes:
        return self.decompressor(data)


def as_dict(obj: typing.Any) -> dict:
    """returns result of to_rich_dict method if it exists"""
    with contextlib.suppress(AttributeError):
        obj = obj.to_rich_dict()
    return obj


class to_primitive(ComposableApp, skip_not_completed=False):
    """convert an object to primitive python types suitable for serialisation"""

    def __init__(self, convertor: callable = as_dict) -> None:
        self.convertor = convertor

    def main(self, data: typing.Any) -> typing.Any:
        """returns dict from a cogent3 object"""
        return self.convertor(data)


class from_primitive(ComposableApp, skip_not_completed=False):
    """deserialises from primitive python types"""

    def __init__(self, deserialiser: callable = deserialise_object) -> None:
        self.deserialiser = deserialiser

    def main(self, data: typing.Any) -> typing.Any:
        """either json or a dict from a cogent3 object"""
        return self.deserialiser(data)


@define_app
def to_json(data: dict) -> str:
    """Convert primitive python types to json string."""
    return json.dumps(data)


@define_app
def from_json(data: str) -> dict:
    """Convert json string to primitive python types."""
    return json.loads(data)


class tabular(Enum):
    table = "table"
    distances = "distances"
    motif_counts = "motif_counts"
    motif_freqs = "motif_freqs"
    pssm = "pssm"


@singledispatch
def _read_it(path) -> str:
    try:
        data = path.read()
    except AttributeError:
        msg = f"unexpected type {type(path)}"
        raise OSError(msg)
    return data


@_read_it.register
def _(path: os.PathLike) -> str:
    path = path.expanduser().absolute()
    return path.read_text()


@_read_it.register
def _(path: str) -> os.PathLike:
    return _read_it(Path(path))


def _file_path(path: typing.Any) -> typing.Any:
    if isinstance(path, DataMember) and isinstance(path.data_store, DataStoreDirectory):
        return Path(path.data_store.source) / path.unique_id
    return path


def _path_name(path: typing.Any) -> str:
    return getattr(path, "unique_id", getattr(path, "name", str(path)))


def _suffix_parser(path: typing.Any, unaligned_seqs: bool) -> "SequenceParserBase":
    file_suffix, _ = get_format_suffixes(_path_name(path))
    return cogent3._plugin.get_seq_format_parser_plugin(
        file_suffix=file_suffix, unaligned_seqs=unaligned_seqs
    )


def _load_seqs(
    path: str | Path,
    coll_maker: type,
    parser: "SequenceParserBase",
    moltype: c3_moltype.MolType | None = None,
) -> SeqsCollectionType:
    source = _file_path(path)
    if isinstance(source, str | os.PathLike):
        source = Path(source).expanduser()
    if parser.result_is_storage:
        data = parser.loader(source)
    elif isinstance(source, os.PathLike):
        data = dict(iter(parser.loader(source)))
    else:
        # only some readers accept lines, but members of zipped or sqlite
        # stores have no file path
        data = dict(iter(parser.loader(_read_it(source).splitlines())))
    return coll_maker(data, moltype=moltype, source=_path_name(path))


class load_aligned(LoaderApp, cite=cite_cogent3):
    """Loads aligned sequences. Returns an Alignment object."""

    def __init__(
        self,
        moltype: MolTypes | None = None,
        format_name: str | None = None,
        **kwargs: typing.Any,
    ) -> None:
        """
        Parameters
        ----------
        moltype
            molecular type, string or instance, defaults to 'text'
        format_name
            sequence file format. If not specified, it is chosen from each
            file's suffix. Files whose suffix does not identify a format,
            such as .txt, require it.

        Examples
        --------
        See https://cogent3.org/doc/app/app_cookbook/load-aligned.html
        """
        moltype = moltype or "text"
        self.moltype = cogent3.get_moltype(moltype)
        self._parser = (
            None
            if format_name is None
            else cogent3._plugin.get_seq_format_parser_plugin(
                format_name=format_name.lower(), unaligned_seqs=False
            )
        )

    T = SerialisableType | AlignedSeqsType

    def main(self, path: IdentifierType) -> T:
        """returns alignment"""
        parser = self._parser or _suffix_parser(path, unaligned_seqs=False)
        return _load_seqs(path, cogent3.make_aligned_seqs, parser, self.moltype)


class load_unaligned(LoaderApp, cite=cite_cogent3):
    """Loads unaligned sequences. Returns a SequenceCollection."""

    def __init__(
        self,
        *,
        moltype: MolTypes | None = None,
        format_name: str | None = None,
        **kwargs: typing.Any,
    ) -> None:
        """
        Parameters
        ----------
        moltype
            molecular type, string or instance
        format_name
            sequence file format. If not specified, it is chosen from each
            file's suffix. Files whose suffix does not identify a format,
            such as .txt, require it.

        Examples
        --------
        See https://cogent3.org/doc/app/app_cookbook/load-unaligned.html
        """
        moltype = moltype or "text"
        self.moltype = cogent3.get_moltype(moltype)
        self._parser = (
            None
            if format_name is None
            else cogent3._plugin.get_seq_format_parser_plugin(
                format_name=format_name.lower(), unaligned_seqs=True
            )
        )

    T = SerialisableType | UnalignedSeqsType

    def main(self, path: IdentifierType) -> T:
        """returns sequence collection"""
        parser = self._parser or _suffix_parser(path, unaligned_seqs=True)
        seqs = _load_seqs(path, cogent3.make_unaligned_seqs, parser, self.moltype)
        return seqs.degap()


class load_tabular(LoaderApp, cite=cite_cogent3):
    """Loads delimited data. Returns a Table."""

    def __init__(
        self,
        with_title: bool = False,
        with_header: bool = True,
        limit: int | None = None,
        sep: str = "\t",
        strict: bool = True,
        as_type: tabular = "table",
    ) -> None:
        """
        Parameters
        ----------
        with_title
            files have a title
        with_header
            files have a header
        limit
            number of records to read
        sep
            field delimiter
        as_type
            cogent3 type of tabular data
        strict
            all rows MUST have the same number of records

        Examples
        --------
        See https://cogent3.org/doc/app/app_cookbook/load-tabular.html
        """
        self._sep = sep
        self._with_title = with_title
        self._with_header = with_header
        self._limit = limit
        self.strict = strict
        self.as_type = tabular(as_type)

    def _parse(self, data):
        """returns header, records, title"""
        title = header = None
        sep = self._sep
        strict = self.strict
        lines = _read_it(data).splitlines()
        if self._limit:
            lines = lines[: self._limit]
        if self._with_title:
            title = lines.pop(0).strip()
        if self._with_header:
            header = [e.strip() for e in lines.pop(0).strip().split(sep)]

        num_records = None if header is None else len(header)
        rows = []
        for line in lines:
            line = line.strip()
            line = [e.strip() for e in line.split(sep)]
            if num_records is None:
                num_records = len(line)
            if strict and len(line) != num_records:
                msg = f"Inconsistent number of fields: {len(line)} != {num_records}"
                raise AssertionError(
                    msg,
                )
            rows.append(line)

        records = []
        for record in zip(*rows, strict=False):
            record = numpy.array(record, dtype="O")
            try:
                record = record.astype(int)
            except ValueError:
                with contextlib.suppress(ValueError):
                    record = record.astype(float)
            records.append(record)
        records = numpy.array(records, dtype="O").T
        return header, records, title

    def main(self, path: IdentifierType) -> TabularType:
        from cogent3.core.table import Table

        try:
            header, data, title = self._parse(path)
        except Exception as err:
            return NotCompleted("ERROR", self, err.args[0], source=str(path))

        if self.as_type is tabular.table:
            return Table(header=header, data=data, title=title)

        assert data.shape[1] == 3, "Invalid tabular data"

        if self.as_type is tabular.distances:
            # records is of the form [ [dim-1, dim-2, value] for entries in DistanceMatrix ]
            return DistanceMatrix({(e[0], e[1]): e[2] for e in data})

        func = {
            tabular.motif_counts: make_motif_counts_from_tabular,
            tabular.motif_freqs: make_motif_freqs_from_tabular,
            tabular.pssm: make_pssm_from_tabular,
        }

        return func[self.as_type](data)


class load_json(LoaderApp, cite=cite_cogent3):
    """Loads json serialised cogent3 objects from a json file.
    Returns whatever object type was stored."""

    def __init__(self) -> None:
        """
        Examples
        --------
        See: https://cogent3.org/doc/app/app_cookbook/load-json.html
        """

    def main(self, path: IdentifierType) -> SerialisableType:
        """returns object deserialised from json at path"""
        data = _read_it(path)
        identifier, data, completed = load_record_from_json(data)

        result = deserialise_object(data)
        if isinstance(getattr(result, "metadata", None), MetaData):
            if not result.metadata.get("source"):
                result.metadata["source"] = identifier
        else:
            try:
                identifier = getattr(result, "source", identifier)
                result.source = identifier
            except AttributeError:
                pass
        return result


DEFAULT_DESERIALISER = unpickle_it() + from_primitive()


class load_db(LoaderApp, cite=cite_cogent3):
    """Loads serialised cogent3 objects from a db.
    Returns whatever object type was stored."""

    def __init__(self, deserialiser: callable = DEFAULT_DESERIALISER) -> None:
        self.deserialiser = deserialiser

    def main(self, identifier: IdentifierType) -> SerialisableType:
        """returns deserialised object"""
        try:
            data = identifier.read()
        except AttributeError as e:
            msg = f"{identifier} failed because its of type {type(identifier)}"
            raise AttributeError(msg) from e

        # do we need to inject identifier attribute?
        result = self.deserialiser(data)
        if isinstance(getattr(result, "metadata", None), MetaData):
            if not result.metadata.get("source"):
                src = Path(identifier.data_store.source) / identifier.unique_id
                result.metadata["source"] = str(src)
        else:
            with contextlib.suppress(AttributeError):
                identifier = getattr(result, "source", identifier)
                result.source = identifier
        return result


class write_json(WriterApp, cite=cite_cogent3):
    """Writes data in json format."""

    def __init__(
        self,
        data_store: DataStoreABC,
        id_from_source: typing.Callable[[object], str | None] = get_unique_id,
    ) -> None:
        """
        Parameters
        ----------
        data_store
            A writeable data store.
        id_from_source
            A function for creating a unique identifier based on the data
            source. The default function removes path information and
            filename + compression suffixes.

        Examples
        --------
        See https://cogent3.org/doc/app/app_cookbook/write-json.html
        """
        if not isinstance(data_store, DataStoreABC):
            msg = f"invalid type {type(data_store)!r} for data_store"
            raise TypeError(msg)
        self.data_store = data_store
        self._format = "json"
        self._id_from_source = id_from_source

    def main(
        self,
        /,
        data: SerialisableType,
        *,
        identifier: str | None = None,
    ) -> IdentifierType:
        identifier = identifier or self._id_from_source(data)
        if identifier is None:
            msg = "identifier cannot be None"
            return NotCompleted("ERROR", self, msg, source="unknown")

        if isinstance(data, NotCompleted):
            return self.data_store.write_not_completed(
                unique_id=f"{identifier}.json",
                data=data.to_json(),
            )

        out = make_record_for_json(identifier, data, True)
        data = json.dumps(out)
        return self.data_store.write(unique_id=identifier, data=data)


class write_seqs(WriterApp, cite=cite_cogent3):
    """Write sequences in standard formats."""

    def __init__(
        self,
        data_store: DataStoreABC,
        id_from_source: typing.Callable[[object], str | None] = get_unique_id,
        format_name: str = "fasta",
        warn_unsaved_metadata: bool = False,
        **kwargs: typing.Any,
    ) -> None:
        """
        Parameters
        ----------
        data_store
            A writeable data store.
        id_from_source
            A function for creating a unique identifier based on the data
            source. The default function removes path information and
            filename + compression suffixes.
        format_name
            sequence format
        warn_unsaved_metadata
            if True, emit a UserWarning when the format cannot save the
            collection's metadata

        Examples
        --------
        See https://cogent3.org/doc/app/app_cookbook/write-seqs.html
        """
        if not isinstance(data_store, DataStoreABC):
            msg = f"invalid type {type(data_store)!r} for data_store"
            raise TypeError(msg)
        self.data_store = data_store
        self._formatter = cogent3._plugin.get_seq_format_writer_plugin(
            format_name=format_name.lower(),
        )
        self._id_from_source = id_from_source
        self._warn_unsaved_metadata = warn_unsaved_metadata

    def main(
        self,
        /,
        data: SeqsCollectionType,
        *,
        identifier: str | None = None,
    ) -> IdentifierType:
        identifier = identifier or self._id_from_source(data)
        if identifier is None:
            msg = "identifier cannot be None"
            return NotCompleted("ERROR", self, msg, source="unknown")

        if isinstance(data, NotCompleted):
            return self.data_store.write_not_completed(
                unique_id=f"{identifier}.json",
                data=data.to_json(),
            )

        if self._warn_unsaved_metadata:
            warn_if_metadata_unsaved(
                data.metadata_to_save(), self._formatter, stacklevel=2
            )
        data = self._formatter.formatted(data)
        return self.data_store.write(unique_id=identifier, data=data)


class write_tabular(WriterApp, cite=cite_cogent3):
    """Writes tabular data in text format supported by the cogent3 Table object."""

    def __init__(
        self,
        data_store: DataStoreABC,
        id_from_source: typing.Callable[[object], str | None] = get_unique_id,
        format_name: str = "tsv",
        **kwargs: typing.Any,
    ) -> None:
        """
        data_store
            A writeable data store.
        id_from_source
            A function for creating a unique identifier based on the data
            source. The default function removes path information and
            filename + compression suffixes.
        format_name
            tabular format, e.g. 'csv' or 'tsv'

        Examples
        --------
        See https://cogent3.org/doc/app/app_cookbook/write-tabular.html
        """
        if not isinstance(data_store, DataStoreABC):
            msg = f"invalid type {type(data_store)!r} for data_store"
            raise TypeError(msg)
        self.data_store = data_store
        self._id_from_source = id_from_source
        self._format = format_name

    def main(
        self,
        /,
        data: TabularType,
        *,
        identifier: str | None = None,
    ) -> IdentifierType:
        identifier = identifier or self._id_from_source(data)
        if identifier is None:
            msg = "identifier cannot be None"
            return NotCompleted("ERROR", self, msg, source="unknown")

        if isinstance(data, NotCompleted):
            return self.data_store.write_not_completed(
                unique_id=f"{identifier}.json",
                data=data.to_json(),
            )

        output = data.to_string(format_name=self._format)
        return self.data_store.write(unique_id=identifier, data=output)


DEFAULT_SERIALISER = to_primitive() + pickle_it()


class write_db(WriterApp, skip_not_completed=False, cite=cite_cogent3):
    """Write serialised objects to a database instance."""

    def __init__(
        self,
        data_store: DataStoreABC,
        id_from_source: typing.Callable[[object], str | None] = get_unique_id,
        serialiser: callable = DEFAULT_SERIALISER,
    ) -> None:
        """
        data_store
            A writeable data store.
        id_from_source
            A function for creating a unique identifier based on the data
            source. The default function removes path information and
            filename + compression suffixes.
        serialiser
            A callable for serialising input data. By default, it converts
            data into primitive python data types, pickling the result.

        Examples
        --------
        See https://cogent3.org/doc/app/app_cookbook/write-db.html
        """
        if not isinstance(data_store, DataStoreABC):
            msg = f"invalid type {type(data_store)!r} for data_store"
            raise TypeError(msg)
        self.data_store = data_store
        self._serialiser = serialiser
        self._id_from_source = id_from_source

    def main(
        self,
        /,
        data: SerialisableType,
        *,
        identifier: str | None = None,
    ) -> IdentifierType:
        identifier = identifier or self._id_from_source(data)
        if identifier is None:
            msg = "identifier cannot be None"
            return NotCompleted("ERROR", self, msg, source="unknown")

        blob = self._serialiser(data)
        if isinstance(data, NotCompleted):
            return self.data_store.write_not_completed(unique_id=identifier, data=blob)

        if self.data_store.record_type is None:
            self.data_store.record_type = data

        return self.data_store.write(unique_id=identifier, data=blob)
