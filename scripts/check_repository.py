"""Offline repository health checks. Full CFF schema check is documented separately."""
from pathlib import Path
import ast
import importlib.metadata
import json
import re
import tomllib
from urllib.parse import urlsplit, unquote
import xml.etree.ElementTree as ET
from PIL import Image, ImageSequence
import yaml

ROOT=Path(__file__).resolve().parents[1]

def anchors(text):
    ids=set(re.findall(r'<a\s+(?:id|name)="([^"]+)"',text))
    for heading in re.findall(r'^#{1,6}\s+(.+)$',text,re.M):
        slug=re.sub(r'[^\w\-\s]','',heading.lower()).replace(' ','-')
        ids.add(slug)
    return ids


def main():
    required=['README.md','LICENSE','CITATION.cff','CONTRIBUTING.md','CODE_OF_CONDUCT.md',
              'CHANGELOG.md','requirements.txt','environment.yml','.gitignore','pyproject.toml',
              'docs/validation.md','results/results.json','src/bvp4/solver.py']
    for name in required:
        assert (ROOT/name).is_file(), f'Missing {name}'
    checked_links=0
    for path in ROOT.rglob('*.md'):
        text=path.read_text()
        # Ignore examples and placeholder URLs in code fences.
        text=re.sub(r'```.*?```','',text,flags=re.S)
        targets=re.findall(r'\[[^\]]*\]\(([^)\s]+)\)',text)
        targets+=re.findall(r'(?:href|src)="([^"]+)"',text)
        for target in targets:
            url=urlsplit(target)
            if url.scheme or target.startswith('//'): continue
            dest=(path.parent/unquote(url.path)).resolve() if url.path else path
            assert dest.is_relative_to(ROOT), f'Link escapes repository: {target}'
            assert dest.exists(), f'Broken link in {path.name}: {target}'
            if url.fragment and dest.suffix=='.md':
                assert unquote(url.fragment) in anchors(dest.read_text()), f'Bad anchor {target}'
            checked_links+=1
    python_files=list(ROOT.rglob('*.py'))
    for path in python_files: ast.parse(path.read_text(),filename=str(path))
    for path in list(ROOT.rglob('*.yml'))+list(ROOT.rglob('*.yaml')):
        doc=yaml.load(path.read_text(),Loader=yaml.BaseLoader)
        assert isinstance(doc,dict),f'Not a YAML mapping: {path}'
        if path.parent.name=='workflows':
            assert {'name','on','jobs'}<=doc.keys(),f'Invalid workflow skeleton: {path}'
            for job in doc['jobs'].values():
                assert 'runs-on' in job and job.get('steps')
                for step in job['steps']:
                    assert ('run' in step)^('uses' in step),f'Invalid step: {step}'
    cff=yaml.safe_load((ROOT/'CITATION.cff').read_text())
    assert cff['cff-version']=='1.2.0'
    assert all(cff.get(k) for k in ['title','message','authors'])
    assert cff['authors'][0]['family-names']=='Khuddush'
    assert 'doi' not in cff or re.fullmatch(r'10\.\d{4,9}/\S+',cff['doi'])
    for author in cff['authors']:
        assert re.fullmatch(r'https://orcid.org/\d{4}-\d{4}-\d{4}-[\dX]{4}',author['orcid'])
    svg_files=list(ROOT.rglob('*.svg'))
    for path in svg_files:
        tree=ET.parse(path)
        assert tree.getroot().tag.endswith('svg')
        assert not any(e.tag.split('}')[-1] in {'script','animate','animateTransform','foreignObject'} for e in tree.iter())
    gifs=list(ROOT.rglob('*.gif'))
    for path in gifs:
        with Image.open(path) as im:
            assert im.is_animated and im.n_frames>1, f'Not animated: {path}'
            assert im.info.get('loop')==0
            digests=set()
            for frame in ImageSequence.Iterator(im):
                assert frame.info.get('duration',0)>0
                frame.load()
                import hashlib
                digests.add(hashlib.sha256(frame.convert('RGB').tobytes()).digest())
            assert len(digests)>1
    for path in ROOT.rglob('*.png'):
        with Image.open(path) as im: im.verify()
    for path in ROOT.rglob('*.pdf'):
        assert path.parent==ROOT/'figures/static', f'Unexpected PDF: {path}'
        assert path.read_bytes().startswith(b'%PDF-')
    for path in ROOT.rglob('*.tex'):
        assert path.parent==ROOT/'results' and path.name.startswith('table_'), f'Unexpected TeX: {path}'
        assert '\\documentclass' not in path.read_text()
    for path in ROOT.rglob('*.ipynb'):
        nb=json.loads(path.read_text())
        assert nb['nbformat']==4
        for cell in nb['cells']:
            if cell['cell_type']=='code': ast.parse(''.join(cell['source']))
    requirements=[]
    for line in (ROOT/'requirements.txt').read_text().splitlines():
        if not line or line.startswith('#'): continue
        name,version=line.split('==')
        assert importlib.metadata.version(name)==version, f'Dependency mismatch: {line}'
        requirements.append(line)
    project=tomllib.loads((ROOT/'pyproject.toml').read_text())
    assert project['project']['dependencies']==requirements
    print(f'PASS: {checked_links} local links/anchors; {len(python_files)} Python files; '
          f'{len(svg_files)} SVGs; {len(gifs)} multi-frame GIFs; YAML, CFF fields, dependencies and manuscript exclusion.')
    print('This is local validation, not a claim of a completed hosted GitHub Actions run.')

if __name__=='__main__': main()
