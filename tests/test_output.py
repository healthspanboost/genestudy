import json
import re

from genestudy.investigate import output

from test_remedies import run


def test_save_writes_three_files(tmp_path):
    tree, _, _ = run(tmp_path)
    tree.nodes["n1"].facts = [{"text": "</script><script>alert(1)</script>", "source": "x"}]
    paths = output.save(tree, tmp_path / "reports")
    assert {p.name for p in paths.values()} == {"report.md", "tree.json", "tree.html"}
    assert paths["report"].parent.name.endswith("-iron-overload")
    md = paths["report"].read_text()
    assert md.startswith("# iron overload: root-cause investigation")
    assert "[n1](tree.html#n1)" in md and "reference [n42] is not in the tree" in md
    data = json.loads(paths["json"].read_text())
    assert data["format"] == "genestudy-tree/1" and data["nodes"]["n1"]["name"] == "HFE"
    html = paths["html"].read_text()
    assert html.count("</script>") == 2          # the data can't close its script tag
    assert not re.search(r'<(script|link)[^>]*(src|href)=', html)  # nothing loaded from outside
    assert "innerHTML" not in html
    embedded = re.search(r'id="data">(.*?)</script>', html, re.S).group(1)
    assert json.loads(embedded)["nodes"]["n1"]["facts"][0]["text"].startswith("</script>")


def test_each_run_gets_its_own_folder(tmp_path):
    tree, _, _ = run(tmp_path)
    a = output.save(tree, tmp_path / "r")["json"].parent
    tree.condition = "Lactose / Intolerance!"
    b = output.save(tree, tmp_path / "r")["json"].parent
    assert a != b and b.name.endswith("lactose-intolerance")
    c = output.save(tree, tmp_path / "r")["json"].parent
    assert c != b
