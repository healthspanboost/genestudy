from genestudy import files


def test_diagnose(tmp_path, monkeypatch):
    db = tmp_path / "ref.db"
    assert files.diagnose(db, need_write=True) is None            # can be created
    assert "folder" in files.diagnose(tmp_path / "no" / "ref.db") and "does not exist" in \
        files.diagnose(tmp_path / "no" / "ref.db")
    monkeypatch.setattr("os.access", lambda *a: False)
    assert "can't be created" in files.diagnose(db, need_write=True)
    db.write_text("")
    assert "not readable" in files.diagnose(db)
    monkeypatch.setattr(files, "_in_docker", lambda: True)
    assert "--user $(id -u):$(id -g)" in files.diagnose(db)


def test_download_error_names_the_site(tmp_path):
    import pytest
    from genestudy.download import DownloadError, download
    with pytest.raises(DownloadError) as e:
        download("https://127.0.0.1:9/nothing.txt", tmp_path / "x.txt")
    assert "127.0.0.1" in str(e.value) and "--dir" in str(e.value)
    assert not (tmp_path / "x.txt.part").exists()


def test_fetch_uses_local_dir_when_site_unreachable(tmp_path, monkeypatch):
    from pathlib import Path
    from genestudy import download, reactions
    fix = Path(__file__).parent / "fixtures" / "reactions"

    def unreachable(url):
        raise download.DownloadError(url, OSError("Connection refused"))
    monkeypatch.setattr(reactions, "remote_release", unreachable)
    monkeypatch.setattr(download, "download", unreachable)  # nothing may be downloaded

    conn = reactions.connect(tmp_path / "ref.db")
    updated, counts = reactions.fetch(conn, tmp_path / ".cache", local_dir=fix)
    assert updated and counts and reactions.current_release(conn) == "local files"


def test_obtain_prefers_local_file(tmp_path):
    from genestudy.download import obtain
    (tmp_path / "names.tsv.gz").write_bytes(b"x")
    got = obtain("https://ftp.ebi.ac.uk/a/names.tsv.gz", tmp_path / ".cache", tmp_path)
    assert got == tmp_path / "names.tsv.gz"
