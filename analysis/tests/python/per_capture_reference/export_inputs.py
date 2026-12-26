"""Write shared counts for export_reference.R; no package outputs enter the suite."""
import json
from pathlib import Path
import sys

from scipy.io import mmwrite

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from per_capture_fixture import fixture

root = Path(sys.argv[1])
for name, small in [('multi', False), ('small', True)]:
    out = root / name
    out.mkdir(parents=True, exist_ok=False)
    a = fixture(small)
    a.write_h5ad(out / 'input.h5ad')
    mmwrite(out / 'counts.mtx', a.X.T.astype('int64'), symmetry='general')
    a.obs.rename_axis('barcode').to_csv(out / 'cell_metadata.tsv', sep='\t')
    a.var.rename_axis('gene_id').to_csv(out / 'genes.tsv', sep='\t')
    config = dict(seed=1, cell_metadata=str((out / 'cell_metadata.tsv').resolve()),
                  doublet_method='doubletfinder', doubletfinder={'annotation_nn': 'annoy'},
                  capture_doublet_seeds={'DMSO1': 59088371, 'DASA1': 153713598},
                  min_rna_counts=50, min_rna_genes=30, min_atac_fragments=25,
                  min_tsse=1, max_nucleosome=2)
    (out / 'config.json').write_text(json.dumps(config, indent=2) + '\n')
