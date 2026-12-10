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
