import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASES = ROOT / "app" / "public" / "course" / "cases.json"
QUERIES = ROOT / "demo-data" / "queries.json"


def test_course_cases_are_real_demo_records():
    pack = json.loads(CASES.read_text(encoding="utf-8"))
    assert pack["schema"] == "landfall.course.v1"
    cases = pack["cases"]
    assert len(cases) == 6
    demo = {row["query"] for row in json.loads(QUERIES.read_text(encoding="utf-8"))["queries"]}
    ids = []
    for case in cases:
        ids.append(case["id"])
        assert case["query"] in demo, case["query"]
        assert case["href"].startswith("#/v/")
        assert case["questions"], case["id"]
        for question in case["questions"]:
            labels = [ch.get("label") for ch in question["choices"]]
            assert all(isinstance(label, dict) and label.get("zh") and label.get("en") for label in labels)
            assert any(ch.get("correct") for ch in question["choices"])
        for key in ("reveal", "discuss", "misread", "instructor"):
            assert case[key]
    assert ids == [
        "braf-v600e",
        "egfr-t790m",
        "abl1-t315i",
        "kras-g12c",
        "brca2-m1v",
        "kras-g12d",
    ]
