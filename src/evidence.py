"""Stream the named ICE Data sheet with strict header and release checks."""
import re,zipfile,xml.etree.ElementTree as ET
from .core import check

def ice(path,col):
    check(col in ('G','F'),'unknown ICE release')
    acute=col=='G'
    required={'Data Version','Data Name','Record ID','CASRN','DTXSID','Species','Assay','Endpoint','Response','Response Unit','Reference'}
    required.update({'Response Modifier','Mixture'} if acute else {'Route','Critical Effect','Study ID'})
    with zipfile.ZipFile(path) as z:
        book=ET.fromstring(z.read('xl/workbook.xml'))
        sheets=[e for e in book.findall('.//{*}sheet') if e.get('name')=='Data']
        check(len(sheets)==1,'missing or duplicated Data sheet')
        key=next(v for k,v in sheets[0].attrib.items() if k.endswith('}id'))
        links=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        target,=[r.get('Target') for r in links if r.get('Id')==key]
        sheet=target.lstrip('/') if target.startswith('/') else 'xl/'+target
        check(sheet.startswith('xl/worksheets/') and '..' not in sheet,'unexpected worksheet')
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            strings=[''.join(e.itertext()) for e in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        header=None
        with z.open(sheet) as fh:
            for _,r in ET.iterparse(fh):
                if not r.tag.endswith('}row'):continue
                d={}
                for c in r.findall('{*}c'):
                    v=c.findtext('{*}v','')
                    k=re.sub('[0-9]','',c.get('r'))
                    if c.get('t')=='inlineStr':v=''.join(c.find('{*}is').itertext())
                    if c.get('t')=='s' and v:
                        check(v.isdigit() and int(v)<len(strings),'bad shared string')
                        v=strings[int(v)]
                    d[k]=v.strip()
                line=r.get('r')
                r.clear()
                if not header:
                    if 'CASRN' not in d.values():continue
                    check(all(list(d.values()).count(k)==1 for k in required),'ICE column mismatch')
                    header={v:k for k,v in d.items()}
                elif d.get(header['CASRN']):
                    check(d.get(header['Data Version'],'').upper()==('V1.0' if acute else 'V2.0')
                          and d.get(header['Data Name'])==('Acute Oral Toxicity' if acute else 'DART'),'ICE release mismatch')
                if d.get(header['CASRN']):yield line,d[header['CASRN']],d
        check(header is not None,'missing ICE header')
