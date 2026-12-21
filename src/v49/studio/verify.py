"""Offline artifact and data-split verification. No UI automation."""
from pathlib import Path
import sys,json,csv,hashlib,re
import numpy as np
from PIL import Image

def main(out,app,app48,sections):
    def table(name):
        with (out/(name+'.csv')).open() as fp:return list(csv.DictReader(fp))
    def doc(name):return json.loads((out/(name+'.json')).read_text())
    def digest(path):
        with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
    scale=doc('scale')
    for label,folder in [('V14.46',app),('V14.48',app48)]:
        meta=scale['versions'][label]
        assert digest(folder/'dense.raw')==meta['dense_sha256']
        assert digest(folder/'YA14.bin')==meta['pack_sha256']
    for k in ('placement','landmarks','wrap','thickness'):
        assert digest(sections/(k+'.csv'))==scale['source_sha256'][k]
    reg=json.loads((app/'registry.json').read_text())['points']
    profiles=doc('profile')
    cameras=doc('cameras')
    assert len(cameras)==12 and len(profiles)==5
    layers=json.loads((out/'layers.js').read_text().split('=',1)[1].strip().rstrip(';'))
    assert layers.keys()==cameras.keys()
    for k,c in cameras.items():
        assert not set(c['test'])&set(c['train'])
        assert all(reg[j]['group'] not in ['eyes','brows','globe'] for j in c['test']+c['train'])
        if k in profiles:assert set(profiles[k]['train'])<=set(c['train'])
        r=layers[k]
        with Image.open(out/r['src']) as im:
            assert im.width==r['width'] and im.height>=r['height']
        for p in r['planes']:
            with Image.open(out/(k+'_'+p['key']+'.png')) as im:
                assert im.size==(3*r['width'],3*r['height']) and im.getextrema()[-1]==(0,255)
    for path in re.findall('href="([^"]+)"',(out/'review.html').read_text(encoding='utf-8-sig')):
        assert (out/path).is_file()
    gaps=table('clearance');brackets=table('brackets')
    assert len(gaps)==len(brackets)==404
    idx=lambda r:(r['side'],r['blink'],r['direction'])
    assert len(set(map(idx,gaps))&set(map(idx,brackets)))==404
    assert all(int(r['pairs_below'])==0 and int(r['pairs_above'])>0 for r in brackets)
    for side in 'LR':
        for mode in ('front','virtual'):
            rows=[r for r in gaps if r['side']==side and r['direction']==mode]
            assert sorted(int(r['blink']) for r in rows)==list(range(101))
            m=min(rows,key=lambda r:float(r['gap_model_mm']))
            print(side,mode,m['blink'],m['gap_model_mm'])
    for key in ('ring','front_edge'):
        rows=[r for r in table('transfer') if r['mode']=='free' and r['fit']=='pooled' and r['view'] in profiles]
        assert len(rows)==5
        for stage in ['before','after']:
            print(key,stage,np.round([float(r[f'{key}_{stage}_px']) for r in rows],3))
    for path in out.glob('*.png'):
        with Image.open(path) as img:img.verify()
    print('24 overlays, 12 references, 404 bracket and input checks passed')
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
