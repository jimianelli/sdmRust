"""Verify help preservation and the built companion-vignette inventory."""
from pathlib import Path
import hashlib,re,tarfile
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
    assert 'sdmTMB and sdmRust comparison' in s and 'sdmRust::benchmark_comparison()' in s,f
    assert 'Upstream sdmTMB reference material' in s,f
archive=root.parent/'sdmRust_0.2.0.tar.gz'
with tarfile.open(archive) as tf:
    html=[n for n in tf.getnames() if n.startswith('sdmRust/inst/doc/') and n.endswith('.html')]
    assert len(html)==26,len(html)
    for n in html:
        s=tf.extractfile(n).read().decode()
        assert 'sdmTMB and sdmRust comparison' in s and 'sdmRust_ms' in s,n
print('PASS: 51 unchanged upstream help files; 26 companion sources and 26 built HTML vignettes with comparison tables.')
