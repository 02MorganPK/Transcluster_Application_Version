from pathlib import Path
import subprocess,json,hashlib,re
from lxml import etree
from PIL import Image,ImageDraw
from zipfile import ZipFile,ZIP_STORED,ZIP_DEFLATED
import pandas as pd

H=Path(__file__).resolve().parent;D=H/'report/preview';D.mkdir(exist_ok=True)
report={}
for name in ['MODEL_COMPARISON_ZH','ALL_SCENARIOS_ZH']:
    path=H/'report'/f'{name}.pdf'
    info=subprocess.check_output(['pdfinfo',str(path)],text=True)
    pages=int(re.search(r'Pages:\s*(\d+)',info)[1])
    xml=subprocess.check_output(['pdftotext','-bbox',str(path),'-'])
    tree=etree.fromstring(xml);ns={'h':'http://www.w3.org/1999/xhtml'};outside=[]
    for i,p in enumerate(tree.xpath('//h:page',namespaces=ns),1):
        w=float(p.get('width'));h=float(p.get('height'))
        for x in p.xpath('.//h:word',namespaces=ns):
            if float(x.get('xMin'))<0 or float(x.get('yMin'))<0 or float(x.get('xMax'))>w or float(x.get('yMax'))>h:
                outside.append(dict(page=i,text=x.text,bounds=dict(x.attrib)))
    report[name]=dict(pages=pages,outside=outside)
    if name=='MODEL_COMPARISON_ZH':
        subprocess.run(['pdftoppm','-r','75','-png',str(path),str(D/'main')],check=True,stdout=subprocess.DEVNULL)
    else:
        for p in [1,40,81,120]:subprocess.run(['pdftoppm','-f',str(p),'-l',str(p),'-r','80','-png','-singlefile',str(path),str(D/f'all_{p}')],check=True,stdout=subprocess.DEVNULL)
imgs=sorted(D.glob('main-*.png'))
for base in range(0,len(imgs),6):
    canvas=Image.new('RGB',(1500,760),'#DDE1E5');draw=ImageDraw.Draw(canvas)
    for j,p in enumerate(imgs[base:base+6]):
        im=Image.open(p).convert('RGB');im.thumbnail((488,345));x=j%3*500+6;y=j//3*380+27
        canvas.paste(im,(x,y));draw.text((x,y-20),str(base+j+1),fill='black')
    canvas.save(D/f'contact_{base//6+1}.jpg')
manifest=json.loads((H/'audit/input_manifest.json').read_text())
report['source_unchanged']=hashlib.sha256(Path(manifest['source']).read_bytes()).hexdigest()==manifest['source_sha256']
report['matrix_source_unchanged']=hashlib.sha256(Path(manifest['matrix_source']).read_bytes()).hexdigest()==manifest['matrix_sha256']
q=pd.read_csv(H/'tables/all_scenario_metrics.csv')
report['scenario_metric_rows']=len(q);report['main_raw_no_mae_improvement']=bool((q[q.model=='Edge-raw'].delta_MAE_vs_V0>0).all())
report['raw_low_mutation_always_upper_bound']=bool((q[(q.model=='Edge-raw')&(q.lambda_mut.isin([.05,.2]))].pred651==1).all())
report['weighted_upper_bound_fraction_max']=float(q[q.model=='Edge-weighted'].pred651.max())
(H/'audit/delivery_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
assert report['source_unchanged'] and report['matrix_source_unchanged']
with ZipFile(H/'report/ALL_PAIR_ESTIMATES.zip','w',ZIP_STORED) as z:
    for p in sorted((H/'pairs').glob('*.csv.gz')):z.write(p,'pairs/'+p.name)
    z.write(H/'README.md','README.md')
with ZipFile(H/'report/REPORTS_AND_TABLES.zip','w',ZIP_DEFLATED) as z:
    for p in sorted((H/'tables').glob('*.csv')):z.write(p,'tables/'+p.name)
    for p in [H/'report/MODEL_COMPARISON_ZH.pdf',H/'report/ALL_SCENARIOS_ZH.pdf']:z.write(p,'report/'+p.name)
    for p in [H/'README.md',H/'RESULTS_ZH.md',H/'run_experiment.py',H/'tie_sensitivity.py',H/'make_report.py']:z.write(p,p.name)
print(json.dumps(report,ensure_ascii=False,indent=2))
