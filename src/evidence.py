"""Stream reference evidence. Never merge distinct experimental records."""
from collections import defaultdict
import csv, json, re, zipfile, xml.etree.ElementTree as ET
from .core import read,check

def ice(path,col):
    with zipfile.ZipFile(path) as z:
        strings=[''.join(e.itertext()) for e in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        with z.open('xl/worksheets/sheet1.xml') as fh:
            for _,r in ET.iterparse(fh):
                if not r.tag.endswith('}row'): continue
                d={}
                for c in r.findall('{*}c'):
                    v=c.findtext('{*}v','')
                    k=re.sub('[0-9]','',c.get('r'))
                    d[k]=strings[int(v)] if c.get('t')=='s' and v else v
                if d.get(col): yield r.get('r'),d[col].strip(),d
                r.clear()
