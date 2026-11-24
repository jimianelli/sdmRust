"""Verify help preservation and the built companion-vignette inventory."""
from pathlib import Path
import sys,tarfile
root=Path(__file__).resolve().parent.parent
up=root.parent/'sdmtmb-upstream'
source=list((root/'inst/upstream/man').glob('*.Rd'))
assert len(source)==51
for f in source:
    assert f.read_bytes()==(up/'man'/f.name).read_bytes(),f
companions=list((root/'vignettes').glob('*.Rmd'))
assert len(companions)==26
for f in companions:
    s=f.read_text()
    measurement = 'ar1-median.csv' if f.stem == 'forecasting' else 'sdmRust::benchmark_comparison()'
    assert 'sdmTMB and sdmRust comparison' in s and measurement in s,f
    assert 'Upstream sdmTMB reference material' in s,f
archive=Path(sys.argv[1]) if len(sys.argv)>1 else root/'sdmRust_0.2.0.tar.gz'
with tarfile.open(archive) as tf:
    html=[n for n in tf.getnames() if n.startswith('sdmRust/inst/doc/') and n.endswith('.html')]
    assert len(html)==26,len(html)
    for n in html:
        s=tf.extractfile(n).read().decode()
        measurement = 'sdmRust (s)' if n.endswith('/forecasting.html') else 'sdmRust_ms'
        assert 'sdmTMB and sdmRust comparison' in s and measurement in s,n
print('PASS: 51 unchanged upstream help files; 26 companion sources and 26 built HTML vignettes with comparison tables.')
