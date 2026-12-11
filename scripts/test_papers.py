import io
import unittest
from contextlib import redirect_stdout, redirect_stderr
from unittest.mock import patch

import papers


class PaperTests(unittest.TestCase):
    def test_no_path_and_disputed_paper(self):
        self.assertEqual(papers.collect({"path": None}), {})
        notes = papers.collect(dict(path=dict(hops=["A", "B"], papers=["PMID:42"]),
                                    brakes_landing_on_path=[], feedback_loops=[],
                                    evidence_notes={"PMID:42": "Disputed sign"}))
        self.assertIn("Evidence review — Disputed sign", notes["42"])

    def test_shared_paper(self):
        claims = [{"text": gene, "verdict": verdict, "papers": ["PMID:1"]}
                  for gene, verdict in [("A", "supported"), ("B", "detour")]]
        notes = papers.collect({"claims": claims})
        entry = papers.ris({"id": "1", "title": "Test\nTitle",
                            "authorList": {"author": [{"lastName": "Lee", "initials": "A"}]}},
                           notes["1"])
        self.assertEqual(entry.count("TY  - JOUR"), 1)
        self.assertIn("AU  - Lee, A", entry)
        self.assertIn("TI  - Test Title", entry)
        self.assertIn("Shorter alternative to [detour] B", entry)
        self.assertIn("Route for [supported] A", entry)

    def test_filter(self):
        notes = papers.collect(dict(path=dict(hops=list("ABC"), papers=["PMID:1", "PMID:2"]),
                                    brakes_landing_on_path=[dict(from_gene="D", to_gene="A", paper="PMID:3")],
                                    feedback_loops=[dict(return_hops=list("CA"), return_papers=["PMID:4"])]))
        records = {"1": dict(id="1", title="Open", isOpenAccess="Y"),
                   "2": dict(id="2", title="Closed", isOpenAccess="N"),
                   "3": dict(id="3", title="Unknown")}
        with redirect_stdout(io.StringIO()) as out, redirect_stderr(io.StringIO()) as err:
            papers.render(notes, records, True, True)
        self.assertEqual(out.getvalue().count("TY  - JOUR"), 1)
        self.assertIn("Shortest path A -> B", out.getvalue())
        self.assertIn("Missing metadata", err.getvalue())
        self.assertIn("1 of 4", err.getvalue())

    @patch("papers.urlopen")
    def test_batch(self, request):
        request.return_value.__enter__.return_value.read.return_value = b'{"resultList":{"result":[]}}'
        papers.fetch([str(x) for x in range(1, 42)])
        self.assertEqual(request.call_count, 2)
