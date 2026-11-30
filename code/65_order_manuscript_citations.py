"""Keep numerical citations and the bibliography in first-appearance order."""
from pathlib import Path
import re,json
p=Path('manuscript/full_manuscript.md');s=p.read_text(encoding='utf8')
body,tail=s.split('## References\n\n');refs,legends=tail.split('## Figure legends')
records={int(m.group(1)):m.group(2) for m in re.finditer(r'^(\d+)\. (.+)$',refs,re.M)}
mapping={}
def expand(text):
    result=[]
    for part in text.split(','):
        if '–' in part or '-' in part:
            a,b=map(int,re.split('[–-]',part));result.extend(range(a,b+1))
        else:result.append(int(part))
    return result
def replace(m):
    vals=[]
    for v in expand(m.group(1)):
        assert v in records,v
        if v not in mapping:mapping[v]=len(mapping)+1
        vals.append(mapping[v])
    vals=sorted(set(vals));chunks=[];i=0
    while i<len(vals):
        j=i
        while j+1<len(vals) and vals[j+1]==vals[j]+1:j+=1
        chunks.append(f'{vals[i]}–{vals[j]}' if j-i>=2 else ','.join(map(str,vals[i:j+1])))
        i=j+1
    return '['+','.join(chunks)+']'
body=re.sub(r'\[(\d+(?:[,–-]\d+)*)\]',replace,body)
assert set(records)==set(mapping),(set(records)-set(mapping))
ordered='\n'.join(f'{mapping[old]}. {records[old]}' for old in sorted(records,key=mapping.get))
p.write_text(body+'## References\n\n'+ordered+'\n\n## Figure legends'+legends,encoding='utf8')
Path('analysis_cache/literature_revision/citation_order_map.json').write_text(json.dumps(mapping,indent=2),encoding='utf8')
print('ORDERED',len(records),'REFERENCES')
