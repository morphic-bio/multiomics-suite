"""Known-answer reporting check; no biological result or threshold is fitted."""
import csv
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import h5py


class FindingsTest(unittest.TestCase):
    def test_gene_ids_corrections_missingness_and_unscorable_motif(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            genes = root / 'published.txt'
            genes.write_text(''.join(f'G{i}\n' for i in range(138)))
            obj = root / 'input.h5mu'
            with h5py.File(obj, 'w') as data:
                var = data.create_group('mod/rna/var')
                var['_index'] = ['e0', 'e1', 'e2']
                var['gene_symbols'] = ['G0', 'G1', 'ZFPM2']
            effects = root / 'effects'; (effects / 'tables').mkdir(parents=True)
            (effects / 'run_record.json').write_text('{}\n')
            fields = ['stratum', 'target', 'control', 'feature', 'effect', 'padj', 'padj_bonferroni']
            def table(path, columns, records):
                with path.open('w') as handle:
                    writer = csv.writer(handle, delimiter='\t')
                    writer.writerow(columns); writer.writerows(records)
            table(effects / 'tables/rna_perturbation_effects.tsv', fields, [
                ['DASA', 'HIC2', 'NT', 'e0', 1, .02, .2],
                ['DASA', 'HIC2', 'NT', 'e1', -1, .0002, .001],
                ['DASA', 'HIC2', 'NT', 'e2', -.5, .01, .03]])
            table(effects / 'tables/atac_perturbation_effects.tsv', fields, [
                ['DASA', 'HIC2', 'NT', 'chr1:10-20', .3, .002, .03],
                ['DASA', 'HIC2', 'NT', 'chr1:30-40', -.2, .01, .04],
                ['DASA', 'HIC2', 'NT', 'chr1:50-60', 'NA', 'NA', 'NA']])
            motifs = root / 'motifs.tsv'
            table(motifs, ['motif', 'fold_enrichment', 'padj', 'status'], [
                ['MA0738.1', 'NA', 'NA', 'unscorable']])
            out = root / 'out'
            argv = [sys.executable, str(Path(__file__).with_name('dasatinib_stage_findings.py')),
                    '--object', str(obj), '--effects', str(effects), '--published-up', str(genes),
                    '--motif-enrichment', str(motifs), '--out', str(out)]
            subprocess.run(argv, check=True, env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
            result = json.loads((out / 'findings.json').read_text())
            self.assertEqual(result['rna']['columns']['padj']['published_up_recovered'], ['G0'])
            self.assertEqual(result['rna']['columns']['padj_bonferroni']['published_up_recovered'], [])
            self.assertEqual(result['rna']['columns']['padj_bonferroni']['published_up_opposite'], ['G1'])
            self.assertEqual(len(result['rna']['published_genes_not_exported']), 136)
            self.assertEqual(result['rna']['ZFPM2'][0]['gene_symbol'], 'ZFPM2')
            self.assertEqual((out / 'gained_peaks_padj_bonferroni.txt').read_text(), 'chr1:10-20\n')
            self.assertFalse(result['motif_enrichment']['evaluable'])
            self.assertEqual(result['motif_activity']['status'], 'not_supplied')


if __name__ == '__main__':
    unittest.main()
