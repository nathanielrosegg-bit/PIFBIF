"""db-stage tests (offline): idempotent UniRef30 staging + completion marker."""

from __future__ import annotations

from pathlib import Path

from pifbif import dbstage


def _make_source(root: Path) -> Path:
    src = root / "src"
    src.mkdir(parents=True)
    for name in dbstage.DB_FILES:
        (src / name).write_bytes(b"x" * 100)
    return src


def test_stage_db_and_marker(tmp_path):
    src = _make_source(tmp_path)
    dst = tmp_path / "dst"
    info = dbstage.stage_db(src, dst)
    assert info["status"] == "ok"
    assert info["files"] == {name: 100 for name in dbstage.DB_FILES}
    assert dbstage.is_staged(dst)
    assert dbstage.uniref30_prefix(dst) == str(dst / dbstage.DB_BASENAME)


def test_stage_db_idempotent(tmp_path):
    src = _make_source(tmp_path)
    dst = tmp_path / "dst"
    dbstage.stage_db(src, dst)
    mtime = (dst / dbstage.DB_FILES[0]).stat().st_mtime_ns
    dbstage.stage_db(src, dst)  # no-op: all files intact
    assert (dst / dbstage.DB_FILES[0]).stat().st_mtime_ns == mtime
    assert dbstage.is_staged(dst)


def test_stage_db_recopies_truncated_file(tmp_path):
    src = _make_source(tmp_path)
    dst = tmp_path / "dst"
    dbstage.stage_db(src, dst)
    (dst / dbstage.DB_FILES[0]).write_bytes(b"x" * 50)  # simulate partial copy
    assert not dbstage.is_staged(dst)
    dbstage.stage_db(src, dst)
    assert dbstage.is_staged(dst)
    assert (dst / dbstage.DB_FILES[0]).stat().st_size == 100


def test_stage_db_missing_source_file(tmp_path):
    src = _make_source(tmp_path)
    (src / dbstage.DB_FILES[0]).unlink()
    try:
        dbstage.stage_db(src, tmp_path / "dst")
    except FileNotFoundError:
        pass
    else:
        raise AssertionError("expected FileNotFoundError for missing source file")


def test_stage_db_stale_marker_revalidated(tmp_path):
    """A marker from a different file set does not count as staged."""
    src = _make_source(tmp_path)
    dst = tmp_path / "dst"
    dbstage.stage_db(src, dst)
    assert not dbstage.is_staged(dst, files=dbstage.DB_FILES[:2])
    # subset that matches exactly does count
    assert dbstage.is_staged(dst, files=dbstage.DB_FILES[:2] + dbstage.DB_FILES[2:])


def _make_source_basenames(root: Path, basenames: list[str]) -> Path:
    src = root / "src"
    src.mkdir(parents=True)
    for b in basenames:
        for name in dbstage.db_files(b):
            (src / name).write_bytes(b"x" * 100)
    return src


def test_stage_dbs_multiple_into_one_dest(tmp_path):
    """Two databases stage into the same dest dir (distinct file names)."""
    basenames = ["UniRef30_2023_02", "Seong2023"]
    src = _make_source_basenames(tmp_path, basenames)
    dst = tmp_path / "dst"
    results = dbstage.stage_dbs(src, dst, basenames)
    assert set(results) == set(basenames)
    for b in basenames:
        assert dbstage.is_staged(dst, b)
        assert dbstage.uniref30_prefix(dst, b) == str(dst / b)
        # each DB's six files are present
        for name in dbstage.db_files(b):
            assert (dst / name).is_file()
    # the two DBs' files coexist without collision
    assert (dst / "UniRef30_2023_02_a3m.ffdata").is_file()
    assert (dst / "Seong2023_a3m.ffdata").is_file()


def test_stage_db_custom_basename(tmp_path):
    """A non-default basename stages its own six files + marker."""
    b = "PHIbase_v4_13"
    src = _make_source_basenames(tmp_path, [b])
    dst = tmp_path / "dst"
    info = dbstage.stage_db(src, dst, b)
    assert info["basename"] == b
    assert info["files"] == {name: 100 for name in dbstage.db_files(b)}
    assert dbstage.is_staged(dst, b)
    assert dbstage.uniref30_prefix(dst, b) == str(dst / b)
    # the default DB is NOT staged (no default marker / files)
    assert not dbstage.is_staged(dst, dbstage.DB_BASENAME)
