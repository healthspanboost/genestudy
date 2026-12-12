import json

import pytest

from genestudy.pubmed import (MAX_READ, PubMed, PubMedTools, QueryRejected, check_query,
                              parse_pmc_paragraphs, parse_pubmed_xml)


def article_xml(pmid, title, pub_types=("Journal Article",), mesh=("Humans",), pmc=None,
                abstract="Lactase activity was measured."):
    pts = "".join(f"<PublicationType>{p}</PublicationType>" for p in pub_types)
    mh = "".join(f"<MeshHeading><DescriptorName>{m}</DescriptorName></MeshHeading>"
                 for m in mesh)
    own = f'<ArticleId IdType="pmc">{pmc}</ArticleId>' if pmc else ""
    return f"""<PubmedArticle><MedlineCitation><PMID>{pmid}</PMID><Article>
      <Journal><JournalIssue><PubDate><Year>2021</Year></PubDate></JournalIssue>
      <ISOAbbreviation>J Test</ISOAbbreviation></Journal>
      <ArticleTitle>{title}</ArticleTitle>
      <Abstract><AbstractText Label="RESULTS">{abstract}</AbstractText></Abstract>
      <PublicationTypeList>{pts}</PublicationTypeList></Article>
      <MeshHeadingList>{mh}</MeshHeadingList></MedlineCitation>
      <PubmedData><ArticleIdList><ArticleId IdType="pubmed">{pmid}</ArticleId>{own}</ArticleIdList>
      <ReferenceList><Reference><ArticleIdList><ArticleId IdType="pmc">PMC999</ArticleId>
      </ArticleIdList></Reference></ReferenceList></PubmedData></PubmedArticle>"""


ARTICLES = {
    "1": article_xml("1", "Probiotic trial", ("Randomized Controlled Trial",), pmc="PMC111"),
    "2": article_xml("2", "Mouse lactase", mesh=("Animals", "Mice")),
    "3": article_xml("3", "Retracted study", ("Journal Article", "Retracted Publication")),
    "4": article_xml("4", "Retraction notice", ("Retraction of Publication",)),
}

PMC_XML = """<pmc-articleset><article><body>
  <sec><title>Introduction</title><p>Lactose is a sugar.</p></sec>
  <sec><title>Methods</title><p>Participants took 500 mg daily for 4 weeks.</p>
    <table-wrap><caption><p>Doses used</p></caption></table-wrap></sec>
  <sec><title>Results</title><p>Symptoms fell.</p></sec>
</body></article></pmc-articleset>"""


class FakePubMed(PubMed):
    """PubMed with E-utilities replaced by canned responses; records each request."""

    def __init__(self, path, search_ids=("1", "2", "3", "4")):
        super().__init__(path)
        self.search_ids = list(search_ids)
        self.calls = []

    def _get(self, endpoint, **params):
        self.calls.append((endpoint, params))
        self.requests += 1
        if endpoint == "esearch.fcgi":
            return json.dumps({"esearchresult": {"idlist": self.search_ids}}).encode()
        if params["db"] == "pmc":
            return PMC_XML.encode()
        ids = params["id"].split(",")
        return ("<PubmedArticleSet>" + "".join(ARTICLES[i] for i in ids if i in ARTICLES)
                + "</PubmedArticleSet>").encode()


@pytest.fixture
def pm(tmp_path):
    return FakePubMed(tmp_path / "cache.db")


@pytest.mark.parametrize("q", ["rs4988235 lactase", "lactase genotype TT", "i6010053 gene",
                               "MCM6 CT heterozygous", "chr2:136608646 variant", "  "])
def test_check_query_rejects_personal_data(q):
    with pytest.raises(QueryRejected):
        check_query(q)


@pytest.mark.parametrize("q", ["lactase persistence probiotics", "MTHFR folate homocysteine",
                               "APOE cholesterol diet", "vitamin D3 supplementation trial"])
def test_check_query_allows_biology_terms(q):
    assert check_query(q) == q


def test_parse_uses_own_pmc_not_reference_list():
    a, b = parse_pubmed_xml("<x>" + ARTICLES["1"] + ARTICLES["2"] + "</x>")
    assert a.pmc == "PMC111" and b.pmc is None
    assert a.study_type == "randomized trial" and a.species == "human"
    assert b.study_type == "animal study" and b.species == "animal"
    assert a.abstract.startswith("RESULTS: ") and a.journal == "J Test" and a.year == "2021"


def test_search_drops_retraction_notices_and_flags_retracted(pm):
    tools = PubMedTools(pm)
    out = tools.pubmed_search("lactose intolerance")
    assert "PMID 4" not in out
    assert "Retracted study [RETRACTED" in out
    assert "free full text" in out.splitlines()[0]
    assert tools.retrieved == {"1", "2", "3"}
    term = pm.calls[0][1]["term"]
    assert "animals[mh]" in term and "genestudy" not in term


def test_include_animal_removes_human_filter(pm):
    PubMedTools(pm).pubmed_search("lactase", include_animal=True)
    assert "animals[mh]" not in pm.calls[0][1]["term"]


def test_rejected_query_sends_nothing(pm):
    out = PubMedTools(pm).pubmed_search("rs4988235")
    assert out.startswith("Query rejected") and pm.calls == []


def test_cache_avoids_repeat_requests(pm):
    pm.search("lactose intolerance")
    n = len(pm.calls)
    pm.search("lactose intolerance")
    pm.read(["1", "2"])
    assert len(pm.calls) == n
    pm.read(["1", "9"])  # only the uncached one is fetched
    assert pm.calls[-1][1]["id"] == "9"


def test_read_caps_and_labels(pm):
    tools = PubMedTools(pm)
    out = tools.pubmed_read(["1", "2", "3", "1", "2", "3", "1"])
    assert f"not read: max {MAX_READ}" in out
    assert "RETRACTED: do not use as evidence" in out
    assert "RESULTS: Lactase activity" in out


def test_pmc_paragraphs_keep_sections_and_captions():
    paras = parse_pmc_paragraphs(PMC_XML)
    assert ("Methods", "Participants took 500 mg daily for 4 weeks.") in paras
    assert ("Methods", "[table-wrap] Doses used") in paras


def test_fulltext_find_and_default_sections(pm):
    tools = PubMedTools(pm)
    out = tools.pubmed_fulltext("1", find="mg dose")
    assert "500 mg daily" in out and "Lactose is a sugar" not in out
    default = tools.pubmed_fulltext("1")
    assert "Symptoms fell" in default and "Lactose is a sugar" not in default
    assert sum(1 for c in pm.calls if c[1].get("db") == "pmc") == 1  # cached
    assert "no free full text" in tools.pubmed_fulltext("2")
    assert "not found" in tools.pubmed_fulltext("77")


def test_run_dispatch(pm):
    tools = PubMedTools(pm)
    assert tools.run("pubmed_search", {"query": "lactase"})[1] is False
    assert tools.run("delete_everything", {})[1] is True
