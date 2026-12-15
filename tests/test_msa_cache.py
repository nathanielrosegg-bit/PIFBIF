"""MSA cache tests (offline): key derivation, store/retrieve, integrity."""

from __future__ import annotations

from pathlib import Path

from pifbif import msa_cache


def _atom(res: str, idx: int) -> str:
    """Minimal PDB ATOM line; only resName (cols 18-20) and resSeq (cols
    23-26) matter for pdb_sequence."""
    return (
        "ATOM"
        "      1"
        "   CA"
        " "
        f"{res:>3s}"
        " A"
        f"{idx:>4d}"
        "      11.000  12.000  13.000  1.00  0.00           C"
    )


def _pdb(tmp_path: Path, residues: list[tuple[str, int]]) -> Path:
    p = tmp_path / "monA.pdb"
    p.write_text("\n".join(_atom(res, idx) for res, idx in residues) + "END\n")
    return p


def test_pdb_sequence_basic(tmp_path):
    pdb = _pdb(tmp_path, [("ALA", 1), ("ARG", 2), ("ASN", 3)])
    assert msa_cache.pdb_sequence(pdb) == "ARN"


def test_pdb_sequence_normalizes_modified_residues(tmp_path):
    pdb = _pdb(tmp_path, [("MSE", 1), ("HIE", 2), ("MEX", 3), ("TYS", 4)])
    assert msa_cache.pdb_sequence(pdb) == "MHCW"


def test_pdb_sequence_skips_non_atom_lines(tmp_path):
    pdb = _pdb(tmp_path, [("ALA", 1), ("GLY", 2)])
    extra = (
        "HETATM  1     O  HOH A   3      1.000   1.000   1.000  1.00  0.00           O\n"
    )
    pdb.write_text(pdb.read_text() + extra)
    assert msa_cache.pdb_sequence(pdb) == "AG"


def test_pdb_sequence_multiple_atoms_per_residue(tmp_path):
    # Two ATOM lines for residue 1 (CA + CB) still yield one residue.
    pdb = _pdb(tmp_path, [("ALA", 1), ("GLY", 2)])
    lines = pdb.read_text().splitlines()
    lines.insert(1, _atom("ALA", 1).replace(" CA ", " CB "))
    pdb.write_text("\n".join(lines) + "\n")
    assert msa_cache.pdb_sequence(pdb) == "AG"


def test_msa_key_same_release_different_prefix():
    k1 = msa_cache.msa_key("ARN", "/dev/shm/uniref30/UniRef30_2021_03")
    k2 = msa_cache.msa_key("ARN", "/lustre/x/uniclust30/UniRef30_2021_03")
    k3 = msa_cache.msa_key("ARN", "/dev/shm/uniref30/UniRef30_2023_01")
    k4 = msa_cache.msa_key("ARQ", "/dev/shm/uniref30/UniRef30_2021_03")
    assert k1 == k2  # same release, different machine prefix
    assert k1 != k3  # different release
    assert k1 != k4  # different sequence


def test_store_and_retrieve(tmp_path):
    src = tmp_path / "fresh.a3m"
    src.write_text(">target 3\nARN\n")
    key = msa_cache.msa_key("ARN", msa_cache.DEFAULT_UNIREF30_PREFIX)
    assert msa_cache.cached_msa(tmp_path, key) is None
    msa_cache.store_msa(tmp_path, key, src)
    cached = msa_cache.cached_msa(tmp_path, key)
    assert cached is not None
    assert cached.read_text() == ">target 3\nARN\n"


def test_truncated_entry_not_served_and_heals(tmp_path):
    src = tmp_path / "fresh.a3m"
    src.write_text(">target 3\nARN\n")
    key = msa_cache.msa_key("ARN", msa_cache.DEFAULT_UNIREF30_PREFIX)
    msa_cache.store_msa(tmp_path, key, src)
    (tmp_path / "msa" / key / "msa.a3m").write_text("partial")
    assert msa_cache.cached_msa(tmp_path, key) is None
    # re-store heals the entry
    msa_cache.store_msa(tmp_path, key, src)
    assert msa_cache.cached_msa(tmp_path, key) is not None


def test_enabled_setting():
    assert msa_cache.enabled({}) is True
    assert msa_cache.enabled({"msa_cache": "true"}) is True
    assert msa_cache.enabled({"msa_cache": "false"}) is False
    assert msa_cache.enabled({"msa_cache": "0"}) is False
    assert msa_cache.enabled({"msa_cache": "off"}) is False
