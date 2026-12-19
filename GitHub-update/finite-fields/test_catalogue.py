"""Verify the portable exports with the standard library."""
import csv
import unittest
from read_catalogue import DATA, MODES, summaries


class CatalogueTest(unittest.TestCase):
    def test_counts(self):
        for by_graph, name in ((False, 'counts.csv'), (True, 'by-graph.csv')):
            with (DATA / name).open(newline='', encoding='utf-8') as src:
                rows = csv.reader(src)
                next(rows)
                for mode in MODES:
                    for row in summaries(mode, by_graph=by_graph):
                        self.assertEqual(next(rows), [str(item) for item in row])
                self.assertIsNone(next(rows, None))

    def test_graph_key(self):
        with (DATA/'graph-key.csv').open(encoding='utf-8') as src:
            names = [(r['n'], r['graph_id']) for r in csv.DictReader(src)]
        with (DATA/'by-graph.csv').open(encoding='utf-8') as src:
            ids = {(r['n'], r['graph_id']) for r in csv.DictReader(src)
                   if r['metrics']=='symmetric'}
        self.assertEqual(len(names),len(ids))
        self.assertEqual(set(names),ids)


if __name__=='__main__':
    unittest.main()
