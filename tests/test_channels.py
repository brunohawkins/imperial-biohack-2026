import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pytest

from pipeline.channels import CHANNEL_COLUMNS, check_channel, read_channel, read_channels, write_channel


def frame(**overrides):
    data = {
        "ensembl_id": ["ENSG00000181634", "ENSG00000115232"],
        "gene_symbol": ["TNFSF15", "ITGA4"],
        "score": [2.0, 1.0],
    }
    data.update(overrides)
    return pd.DataFrame(data)


def test_round_trip_keeps_exactly_three_columns(tmp_path):
    path = write_channel(frame(), "demo", tmp_path)
    assert path == tmp_path / "demo.parquet"
    schema = pq.read_schema(path)
    assert [(f.name, str(f.type)) for f in schema] == [
        ("ensembl_id", "string"),
        ("gene_symbol", "string"),
        ("score", "double"),
    ]
    assert schema.metadata is None  # no pandas index or other baggage
    back = read_channel(path)
    assert list(back.columns) == CHANNEL_COLUMNS
    assert back["score"].dtype == np.float64
    pd.testing.assert_frame_equal(back, frame(), check_dtype=False)


def test_integer_scores_are_stored_as_float64(tmp_path):
    back = read_channel(write_channel(frame(score=[2, 1]), "ints", tmp_path))
    assert back["score"].dtype == np.float64


@pytest.mark.parametrize(
    ("bad", "match"),
    [
        (frame().assign(extra=1), "columns must be exactly"),
        (frame()[["gene_symbol", "ensembl_id", "score"]], "columns must be exactly"),
        (frame(score=[1.0, np.nan]), "non-finite"),
        (frame(score=[1.0, np.inf]), "non-finite"),
        (frame(ensembl_id=["ENSG00000181634", "ENSG00000181634"]), "duplicated"),
        (frame(ensembl_id=["ENSG00000181634.5", "ENSG00000115232"]), "unversioned Ensembl"),
        (frame(ensembl_id=["TNFSF15", "ENSG00000115232"]), "unversioned Ensembl"),
        (frame(ensembl_id=[None, "ENSG00000115232"]), "null values in 'ensembl_id'"),
        (frame(gene_symbol=[None, "ITGA4"]), "null values in 'gene_symbol'"),
        (frame().iloc[:0], "no rows"),
    ],
)
def test_contract_violations_raise_naming_the_field(bad, match):
    with pytest.raises(ValueError, match=match):
        check_channel(bad, "demo")


def test_refuses_to_overwrite_a_parquet_it_did_not_write(tmp_path):
    foreign = tmp_path / "genetics.parquet"
    pd.DataFrame({"gene_symbol": ["NOD2"], "score": [1.0]}).to_parquet(foreign, index=False)
    before = foreign.read_bytes()
    with pytest.raises(FileExistsError, match="refusing to overwrite"):
        write_channel(frame(), "genetics", tmp_path)
    assert foreign.read_bytes() == before


def test_overwriting_its_own_channel_is_allowed(tmp_path):
    write_channel(frame(), "demo", tmp_path)
    write_channel(frame(score=[5.0, 4.0]), "demo", tmp_path)
    assert read_channel(tmp_path / "demo.parquet")["score"].tolist() == [5.0, 4.0]


def test_read_rejects_foreign_schema_and_empty_directory(tmp_path):
    pd.DataFrame({"gene_symbol": ["NOD2"], "score": [1.0]}).to_parquet(tmp_path / "bad.parquet", index=False)
    with pytest.raises(ValueError, match="channel schema must be"):
        read_channel(tmp_path / "bad.parquet")
    with pytest.raises(FileNotFoundError):
        read_channel(tmp_path / "absent.parquet")
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(FileNotFoundError, match="no channel parquets"):
        read_channels(empty)


def test_read_channels_returns_every_channel(tmp_path):
    write_channel(frame(), "a", tmp_path)
    write_channel(frame(), "b", tmp_path)
    assert sorted(read_channels(tmp_path)) == ["a", "b"]
