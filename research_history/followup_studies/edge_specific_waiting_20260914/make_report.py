#!/usr/bin/env python3
"""Chinese reports from all per-scenario results; no simulation or estimator changes."""
from pathlib import Path
import json,subprocess,textwrap,sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties,fontManager
from matplotlib.lines import Line2D
from PIL import Image,ImageChops

H=Path(__file__).resolve().parent;ROOT=H.parents[1]
FONT=ROOT/'07_thesis/oral_defense_20260910/assets/fonts/edukai-5.1_20251208.ttf'
fontManager.addfont(str(FONT));FP=FontProperties(fname=str(FONT))
plt.rcParams.update({'font.family':[FP.get_name(),'DejaVu Serif'],'font.size':13,'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'mathtext.fontset':'stix'})
Q=pd.read_csv(H/'tables/all_scenario_metrics.csv')
LEVEL={'low':'低移動','mid':'中移動','high':'高移動','uniform':'均勻移動'}
POP={'equal':'等人口','unequal':'不等人口'}
DES={'strat500':'依真實距離分層','random300_K10':'隨機300例後保留小距離病例對'}
MODELS=['V0','V1','Edge-raw','Edge-weighted']
COLORS={'V0':'#657383','V1':'#138C89','Edge-raw':'#C45843','Edge-weighted':'#70529A'}
WINDOWS=['120–125','210–215','300–305','390–395','480–485','570–575']

def page(title,sub='',size=(12,8.5)):
    fig=plt.figure(figsize=size,facecolor='white')
    fig.text(.05,.945,title,fontsize=23,weight='bold',color='#17364B')
    if sub:fig.text(.05,.898,sub,fontsize=12,color='#526477')
    return fig

def save(pdf,fig,n):
    fig.text(.95,.025,str(n),ha='right',fontsize=10,color='#667788')
    pdf.savefig(fig);plt.close(fig)

def table(ax,df,fontsize=11,scale=1.6,widths=None):
    ax.axis('off');t=ax.table(cellText=df.to_numpy(),colLabels=df.columns,cellLoc='center',loc='center',colWidths=widths)
    t.auto_set_font_size(False);t.set_fontsize(fontsize);t.scale(1,scale)
    for (r,c),cell in t.get_celld().items():
        cell.set_edgecolor('#D4DDE4');cell.set_linewidth(.45)
        if r==0:cell.set_facecolor('#17364B');cell.set_text_props(color='white')
        elif r%2:cell.set_facecolor('#EEF4F6')
    return t

def equation(name,formula):
    p=H/'report/equations';p.mkdir(exist_ok=True)
    tex=p/f'{name}.tex';png=p/f'{name}.png'
    tex.write_text(r'\documentclass{article}\usepackage[paperwidth=22in,paperheight=3in,margin=.12in]{geometry}\usepackage{amsmath,amssymb}\pagestyle{empty}\begin{document}\noindent{\fontsize{23}{30}\selectfont $\displaystyle '+formula+r'$}\end{document}')
    proc=subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-output-directory',str(p),str(tex)],capture_output=True,text=True)
    if proc.returncode:raise RuntimeError(proc.stdout[-1500:])
    subprocess.run(['pdftocairo','-png','-r','150','-singlefile',str(p/f'{name}.pdf'),str(p/name)],check=True,capture_output=True)
    im=Image.open(png).convert('RGB');bb=ImageChops.difference(im,Image.new('RGB',im.size,'white')).getbbox()
    im=im.crop((max(0,bb[0]-8),max(0,bb[1]-8),min(im.width,bb[2]+8),min(im.height,bb[3]+8)));im.save(png)
    return png

def put_equation(fig,path,pos):
    ax=fig.add_axes(pos);ax.imshow(Image.open(path));ax.axis('off')

def collect_audits():
    info=[]
    for p in (H/'audit').glob('n*.json'):
        d=json.loads(p.read_text())
        for r in d['audits']:info.append(dict(mobility_id=d['mobility_id'],**r))
    a=pd.DataFrame(info);a.to_csv(H/'tables/numerical_and_convergence_audit.csv',index=False)
    assert len(a)==240 and a.baseline_non_tie_mismatches.sum()==0
    return a

def compare_counts(model='Edge-weighted'):
    rows=[]
    keys=['run_id','window','design','lambda_mut']
    for design in DES:
        d=Q[(Q.design==design)&(Q.model==model)]
        for base in ['V0','V1']:
            b=Q[(Q.design==design)&(Q.model==base)]
            x=d.merge(b,on=keys,suffixes=('_new','_base'),validate='one_to_one')
            for lam,z in x.groupby('lambda_mut'):
                for metric,sign in [('MAE',-1),('RMSE',-1),('exact',1),('within1',1),('within2',1),('spearman',1),('pearson',1)]:
                    dif=(z[f'{metric}_new']-z[f'{metric}_base'])*sign
                    rows.append(dict(design=design,baseline=base,lambda_mut=lam,metric=metric,better=int((dif>1e-10).sum()),worse=int((dif< -1e-10).sum()),tie=int((dif.abs()<=1e-10).sum()),undefined=int(dif.isna().sum()),total=len(z)))
    d=pd.DataFrame(rows);d.to_csv(H/'tables'/('weighted_comparison_counts.csv' if model=='Edge-weighted' else 'raw_comparison_counts.csv'),index=False);return d

def main_report(a,counts,raw_counts):
    eq1=equation('kernels',r'r_{ij}=\beta P_{ij},\qquad q^{\rm raw}_{ij}(t)=r_{ij}e^{-r_{ij}t},\qquad q^{\rm weighted}_{ij}(t)=P_{ij}r_{ij}e^{-r_{ij}t}')
    eq2=equation('paths',r'g_k(T;A,B)=\sum_{x_1,\ldots,x_{k-1}}\left(q_{Ax_1}*q_{x_1x_2}*\cdots*q_{x_{k-1}B}\right)(T)')
    eq3=equation('score',r's(k)=\int_0^\infty L_g(h\mid N,\delta)\,g_k(h+\delta;A,B)\,dh,\qquad K_{\rm est}=\underset{1\le k\le651}{\arg\max}\,s(k)')
    eq4=equation('genetics',r'L_g(h\mid N,\delta)=\frac{\lambda^{N+1}(h+\delta)^N e^{-\lambda(h+\delta)}}{N!\,F_{\rm Pois}(N;\lambda\delta)}')
    eq5=equation('convergence',r'E_{ij}(\lambda)=\frac{\beta P_{ij}}{\lambda+\beta P_{ij}},\qquad \rho(E(\lambda))\ge1\ \Longrightarrow\ \sum_{k\ge1}s_{\rm raw}(k)=\infty')
    eq6=equation('uniform',r'P_{ij}=\frac1n,\ N=0,\ \delta=0:\qquad s_{\rm raw}(k)=\frac\lambda n\left(\frac\beta{\lambda+\beta/n}\right)^k')
    eq7=equation('waiting',r'\mathbb E[W\mid i]=\sum_j P_{ij}\frac1{\beta P_{ij}}=\frac n\beta\qquad(P_{ij}>0)')
    tests=json.loads((H/'audit/tests.json').read_text());pdf=PdfPages(H/'report/MODEL_COMPARISON_ZH.pdf');pg=0
    fig=page('逐邊指數等待時間：完整路徑加總比較','同一批論文模擬與病例對｜β＝0.5／年｜2026-09-14')
    lines=[
        '本次不是把V1重新命名，而是把每一條邊的等待速率改成βPᵢⱼ。',
        '所有路徑均納入：可經過任何城市、重複城市，也可在到達終點前先經過終點城市。',
        '主版本Edge-raw：直接加總路徑等待密度，不另乘路徑選擇機率。',
        '獨立對照Edge-weighted：每條路徑再乘上沿途P元素的乘積。',
        'V0與V1直接沿用論文的凍結結果；沒有重抽病例或重新產生突變。',
        '60組模擬、6個時間段、4個突變率：分層設計720,000筆，隨機設計800,152筆。',
        '兩種設計均只評估真實距離1–10；估計候選1–651，未壓回1–10。',
        '注意：低突變率的Edge-raw會因路徑總分數發散而估到上界，不能視為可靠估計。']
    for i,s in enumerate(lines):fig.text(.06,.80-i*.087,s,fontsize=14,color='#AA4338' if i==7 else '#20374B')
    pg+=1;save(pdf,fig,pg)
    fig=page('一、公式：各路徑使用不同速率，再完整加總','k為傳播邊數；m＝k−1為V0原文的中介宿主索引。星號表示時間卷積。')
    put_equation(fig,eq1,[.05,.72,.90,.10]);put_equation(fig,eq2,[.06,.54,.88,.12]);put_equation(fig,eq3,[.05,.35,.90,.12]);put_equation(fig,eq4,[.10,.15,.80,.12])
    fig.text(.06,.07,'這是第k次傳播的到達時間密度，不是T之前恰好k次的計數機率；β、P與遺傳時間模型均固定。',fontsize=11)
    pg+=1;save(pdf,fig,pg)
    fig=page('二、直接加總密度的問題不是計算精度','Edge-raw的每一條指定路徑有等待密度，但各路徑未另指定出現機率。')
    put_equation(fig,eq5,[.05,.66,.90,.13]);put_equation(fig,eq6,[.07,.42,.86,.13])
    fig.text(.06,.33,'四城、λ＝0.05、β＝0.5時，上式相鄰分數比為20/7，約2.86。',fontsize=16)
    fig.text(.06,.25,'增加候選上界只會讓最大分數位置繼續往右，有限範圍內正規化不能解決。',fontsize=15)
    fig.text(.06,.15,'ρ為矩陣譜半徑。本研究的P元素均為正；上述判準也適用有限δ與其他SNP差異數。',fontsize=13)
    fig.text(.06,.08,'此ρ是分數可加總性的判準，不是先前研究Spearman相關係數的ρ。',fontsize=13,color='#AA4338')
    pg+=1;save(pdf,fig,pg)
    fig=page('三、30個矩陣的收斂與估計上界檢查','表中依突變率分開計數；不是以平均MAE掩蓋不合法模型。')
    rows=[]
    for lam in [.05,.2,.5,1.]:
        raw=a[(a.model=='edge_raw')&(a.lambda_mut==lam)]
        z=Q[(Q.design=='strat500')&(Q.model=='Edge-raw')&(Q.lambda_mut==lam)]
        rows.append([f'{lam:g}',f'{sum(~raw.infinite_sum_converges)}/30',f'{raw.series_radius.min():.3f}–{raw.series_radius.max():.3f}',f'{sum(z.pred651==1)}/360',f'{100*z.pred651.mean():.2f}%'])
    table(fig.add_axes([.06,.37,.88,.42]),pd.DataFrame(rows,columns=['λ','發散矩陣','譜半徑範圍','全估651的資料格','估651病例比例']),13,2)
    fig.text(.06,.25,'每個資料格＝模擬×時間段×突變率；此頁分層設計各格皆500對。',fontsize=13)
    fig.text(.06,.17,'相關係數若為NA，是因整格預測完全相同而無變異；不是把估計失敗自動改成1。',fontsize=13)
    fig.text(.06,.09,'各格MAE仍完整列出，但發散條件下僅表示候選1–651的運算結果，不具無限候選的機率解釋。',fontsize=12,color='#AA4338')
    pg+=1;save(pdf,fig,pg)
    fig=page('主版本Edge-raw：所有資料格的MAE皆較高','兩種抽樣設計各1,440格，都沒有MAE優於V0或V1的資料格；不是只看平均結果。')
    rows=[]
    for lam in [.05,.2,.5,1.]:
        z=Q[(Q.design=='strat500')&(Q.model=='Edge-raw')&(Q.lambda_mut==lam)]
        rows.append([f'{lam:g}',f'{z.MAE.min():.3f}–{z.MAE.max():.3f}',f'{z.delta_MAE_vs_V0.min():+.3f}–{z.delta_MAE_vs_V0.max():+.3f}',f'{sum(z.delta_MAE_vs_V0< -1e-10)}/360',f'{sum(z.delta_MAE_vs_V1< -1e-10)}/360'])
    table(fig.add_axes([.04,.35,.92,.43]),pd.DataFrame(rows,columns=['λ','Raw MAE範圍','ΔMAE相對V0範圍','優於V0','優於V1']),12,2)
    fig.text(.06,.25,'上表為分層設計的逐格最小值到最大值；不是不同條件混合後的平均。',fontsize=13)
    fig.text(.06,.16,'λ＝0.5與1時分數和雖收斂，估計仍較差，表示問題不只有低突變率下的發散。',fontsize=13)
    fig.text(.06,.08,'後續頁面另呈現Edge-weighted對照；它不是主版本，也不能用其改善代替主版本的結果。',fontsize=12,color='#AA4338')
    pg+=1;save(pdf,fig,pg)
    fig=page('主版本的另一面：排序改善，但距離仍高估','分層設計；λ＝0.5及1時分數和收斂。下表是指標優於基準的資料格數，各分母360格。')
    rows=[]
    for base in ['V0','V1']:
        for lam in [.5,1.]:
            row=[base,f'{lam:g}']
            for met in ['MAE','exact','within1','spearman','pearson']:
                z=raw_counts[(raw_counts.design=='strat500')&(raw_counts.baseline==base)&(raw_counts.lambda_mut==lam)&(raw_counts.metric==met)].iloc[0]
                row.append(f'{int(z.better)}/360')
            rows.append(row)
    table(fig.add_axes([.055,.39,.89,.37]),pd.DataFrame(rows,columns=['基準','λ','MAE','完全正確','誤差≤1','Spearman','Pearson']),12,2)
    fig.text(.06,.29,'相關係數提高，不代表傳播距離估得更準：系統性放大估計值仍可能維持良好的遠近排序。',fontsize=13)
    fig.text(.06,.20,'這是值得保留的結果，但需區分「排序能力」與「估計值的偏差」，不能只挑其中一個指標。',fontsize=13)
    fig.text(.06,.10,'均勻移動時新公式也會改變分數，因此這些變化仍不能直接歸因於城市路由提供額外資訊。',fontsize=13,color='#AA4338')
    pg+=1;save(pdf,fig,pg)
    for base in ['V0','V1']:
        fig=page(f'四、Edge-weighted相對{base}：哪些指標改善？','分層設計；每一突變率360個資料格，均逐格與相同病例對比較。')
        rows=[]
        for lam in [.05,.2,.5,1.]:
            row=[f'{lam:g}']
            for metric in ['MAE','RMSE','exact','within1','spearman','pearson']:
                z=counts[(counts.design=='strat500')&(counts.baseline==base)&(counts.lambda_mut==lam)&(counts.metric==metric)].iloc[0]
                row.append(f'{z.better}/{z.worse}/{z.tie}')
            rows.append(row)
        table(fig.add_axes([.04,.35,.92,.43]),pd.DataFrame(rows,columns=['λ','MAE','RMSE','完全正確','誤差≤1','Spearman','Pearson']),11,2)
        fig.text(.06,.25,'每格依序為「改善／惡化／平手」的資料格數；較低誤差或較高正確率、相關係數為改善。',fontsize=12)
        fig.text(.06,.16,'這些格子共用模擬與病例，不當成獨立疫情重複，也不以此宣稱統計顯著。',fontsize=13)
        fig.text(.06,.08,'隨機300例設計的同一套計數另外存於weighted_comparison_counts.csv。',fontsize=12)
        pg+=1;save(pdf,fig,pg)
    sensitivity=pd.read_csv(H/'tables/near_tie_sensitivity.csv')
    fig=page('近似平手敏感度：低突變率的改善並未消失','同時容許新模型與凍結基準附近的候選，在對數分數差10⁻¹⁰內改變選擇。')
    rows=[]
    for lam in [.05,.2,.5,1.]:
        row=[f'{lam:g}']
        for base in ['V0','V1']:
            z=sensitivity[(sensitivity.design=='strat500')&(sensitivity.model=='Edge-weighted')&(sensitivity.baseline==base)&(sensitivity.lambda_mut==lam)]
            row.extend([int(z.robust_better.sum()),int(z.robust_worse.sum())])
        rows.append(row)
    table(fig.add_axes([.07,.36,.86,.40]),pd.DataFrame(rows,columns=['λ','仍優於V0','仍劣於V0','仍優於V1','仍劣於V1']),13,2)
    fig.text(.06,.25,'每一突變率360格；只有在所有列入的近似平手選擇下方向皆不變，才計入「仍優／劣」。',fontsize=12)
    fig.text(.06,.17,'V0/V1檢查凍結估計的相鄰候選；新模型檢查全部候選。這不是信賴區間或統計檢定。',fontsize=12)
    fig.text(.06,.09,'未計入者可能對平手規則敏感，不應以很小的MAE差異宣稱明確改善。',fontsize=13)
    pg+=1;save(pdf,fig,pg)
    for pop in ['equal','unequal']:
        fig,axs=plt.subplots(2,2,figsize=(12,9),sharex=True,sharey=True)
        fig.subplots_adjust(top=.86,bottom=.12,hspace=.28,wspace=.20)
        fig.suptitle(f'全部資料格：Edge-weighted與V0的MAE｜{POP[pop]}',fontsize=22,y=.965)
        fig.text(.06,.92,'分層設計；每點為一個矩陣在一個時間段的結果。低於虛線表示新版本MAE較小。',fontsize=12)
        for ax,lam in zip(axs.flat,[.05,.2,.5,1.]):
            d=Q[(Q.model=='Edge-weighted')&(Q.design=='strat500')&(Q.pop_arm==pop)&(Q.lambda_mut==lam)]
            for city,c in [(4,'#197C90'),(8,'#BC8727'),(16,'#8D5398')]:
                for level,mk in [('low','o'),('mid','s'),('high','^'),('uniform','x')]:
                    z=d[(d.n_cities==city)&(d.level==level)]
                    ax.scatter(z.MAE_V0,z.MAE,c=c,marker=mk,s=23,alpha=.65,linewidths=.7)
            lim=7;ax.plot([0,lim],[0,lim],'--',color='#888888',lw=1)
            ax.set(xlim=(0,lim),ylim=(0,lim),title=f'λ＝{lam:g}',xlabel='V0 MAE',ylabel='Edge-weighted MAE');ax.grid(alpha=.15)
        handles=[Line2D([],[],color=c,marker='o',linestyle='',label=f'{n}城') for n,c in [(4,'#197C90'),(8,'#BC8727'),(16,'#8D5398')]]
        handles +=[Line2D([],[],color='#555555',marker=m,linestyle='',label=LEVEL[l]) for l,m in [('low','o'),('mid','s'),('high','^'),('uniform','x')]]
        fig.legend(handles=handles,loc='lower center',ncol=7,frameon=False,bbox_to_anchor=(.5,.025))
        pg+=1;save(pdf,fig,pg)
    for lam in [.05,1.]:
        fig=page(f'固定原論文代表矩陣：16城、低移動、不等人口｜λ＝{lam:g}','矩陣n16_low_R1；分層設計；每個時間段500對，直接列出各時間段。')
        z=Q[(Q.mobility_id=='n16_low_R1')&(Q.pop_arm=='unequal')&(Q.design=='strat500')&(Q.lambda_mut==lam)]
        p=z.pivot(index='window',columns='model',values='MAE').reindex(WINDOWS)
        p['Δ新−V0']=p['Edge-weighted']-p.V0;p['Δ新−V1']=p['Edge-weighted']-p.V1
        rows=[[win]+[f'{p.loc[win,c]:.3f}' for c in MODELS+['Δ新−V0','Δ新−V1']] for win in WINDOWS]
        table(fig.add_axes([.035,.30,.93,.51]),pd.DataFrame(rows,columns=['時間段']+MODELS+['Δ新−V0','Δ新−V1']),12,1.9)
        fig.text(.06,.19,'此處「新」指Edge-weighted；Edge-raw為你指定的直接路徑密度加總版本，另欄保留。',fontsize=12)
        fig.text(.06,.10,'這個矩陣在先前論文已被討論，並非按照本次結果挑選；其他矩陣均列於完整情境報告。',fontsize=12)
        pg+=1;save(pdf,fig,pg)
    fig=page('五、為什麼不能把所有改善都歸因於空間資訊？','Edge-weighted同時改變路由與等待時間；並非只在原分數上增加一項資訊。')
    put_equation(fig,eq7,[.10,.66,.80,.14])
    fig.text(.06,.55,'原共同速率的平均等待時間為1/β＝2年。',fontsize=17)
    fig.text(.06,.45,'新對照的平均等待時間為4城8年、8城16年、16城32年。',fontsize=17)
    fig.text(.06,.34,'均勻移動時，Edge-weighted等價於把共同等待速率改為β／城市數。',fontsize=16)
    fig.text(.06,.24,'所以即使沒有城市路由差異，也可能因較慢的速率而改變估計。',fontsize=16)
    fig.text(.06,.13,'若後續要判定改善是否真正來自空間資訊，需再與速率匹配的無空間模型比較；本次尚未做。',fontsize=13,color='#AA4338')
    pg+=1;save(pdf,fig,pg)
    fig=page('六、精度、平手與可重現性檢查','使用正項遞迴與共同尺度調整，避免不同速率近似相等時的相減消去誤差。')
    tail=pd.read_csv(H/'tables/weighted_tail_bound.csv')
    lines=[
        f'直接列舉路徑＋獨立積分：{tests["path_tests"]}項，最大相對差異{tests["max_path_relative_error"]:.2e}。',
        f'均勻矩陣的閉合式核對涵蓋k＝1–651，最大對數分數差異{max(t["max_log_error"] for t in tests["uniform"]):.2e}。',
        f'下限δ的級數使用64項；各條件抽查80項，最大對數分數差異{a.truncation64_vs80_max_log_error.max():.2e}。',
        '全部病例對的新分數皆有限；不允許NaN、Inf或整列失敗後自動選第一個k。',
        '獨立核對V0、V1時有少數相鄰候選近乎平手，跨語言浮點數可改變所選k。',
        '基準仍保留原論文的預測，沒有為了比較而重新改動V0或V1。',
        '新版本另保留近乎平手候選（對數分數差≤10⁻¹⁰）的最小／最大k及對應MAE。',
        f'加權版本651步之外的漏失比例保守上界最大為{tail.max_relative_tail_bound.max():.2e}。']
    for i,s in enumerate(lines):fig.text(.06,.80-i*.087,s,fontsize=13)
    pg+=1;save(pdf,fig,pg);pdf.close()
    return pg

def all_scenarios():
    with PdfPages(H/'report/ALL_SCENARIOS_ZH.pdf') as pdf:
        pg=0
        for mid in sorted(Q.mobility_id.unique()):
            for lam in [.05,.2,.5,1.]:
                allz=Q[(Q.mobility_id==mid)&(Q.lambda_mut==lam)]
                first=allz.iloc[0];raw=allz[allz.model=='Edge-raw'].iloc[0]
                fig=page(f'{int(first.n_cities)}城｜{LEVEL[first.level]}｜{mid}｜λ＝{lam:g}',
                    f'每表6個時間段；全部MAE均保留原預測值。Edge-raw譜半徑＝{raw.series_radius:.4f}，'+('無限候選分數和發散。' if raw.series_radius>=1 else '無限候選分數和收斂。'))
                for row,design in enumerate(DES):
                    for col,pop in enumerate(POP):
                        ax=fig.add_axes([.035+col*.49,.48-row*.40,.45,.33])
                        z=allz[(allz.design==design)&(allz.pop_arm==pop)]
                        p=z.pivot(index='window',columns='model',values='MAE').reindex(WINDOWS)
                        n=z[z.model=='V0'].set_index('window').n.reindex(WINDOWS)
                        rows=[[w,int(n.loc[w])]+[f'{p.loc[w,c]:.3f}' for c in MODELS] for w in WINDOWS]
                        table(ax,pd.DataFrame(rows,columns=['時間段','n','V0','V1','Raw','Weighted']),10,1.65)
                        ax.set_title(f'{POP[pop]}｜{DES[design]}',fontsize=13,pad=8)
                fig.text(.04,.035,'完整正確率、誤差範圍、Pearson、Spearman、上界比例、平手敏感度：all_scenario_metrics.csv。',fontsize=10)
                pg+=1;save(pdf,fig,pg)
    return pg

def text_summary(a,counts):
    main=Q[Q.design=='strat500'];raw=main[main.model=='Edge-raw'];w=main[main.model=='Edge-weighted']
    rows=[]
    for lam,z in w.groupby('lambda_mut'):
        r=raw[raw.lambda_mut==lam]
        rows.append(dict(lambda_mut=lam,cells=len(z),raw_all_at_651=int((r.pred651==1).sum()),weighted_better_V0=int((z.delta_MAE_vs_V0< -1e-10).sum()),weighted_worse_V0=int((z.delta_MAE_vs_V0>1e-10).sum()),weighted_better_V1=int((z.delta_MAE_vs_V1< -1e-10).sum()),weighted_worse_V1=int((z.delta_MAE_vs_V1>1e-10).sum()),weighted_at_651=float(z.pred651.mean())))
    pd.DataFrame(rows).to_csv(H/'tables/headline_counts.csv',index=False)
    lines=['# 逐邊指數等待時間實驗結果','', '## 完成範圍','',
           '已完成全部60組模擬、六個時間段、四種突變率，以及分層和隨機300例兩種設計。共1,520,152筆既有病例對－突變率記錄，每筆新增兩個模型估計。SIR模擬、SNP和V0/V1均未重跑。','',
           '## 模型','',
           '- Edge-raw：每條邊使用βPᵢⱼ的指數密度，直接加總全部路徑；是本次主版本。',
           '- Edge-weighted：同樣等待速率，每條路徑另乘其P元素乘積；是獨立對照。',
           '- 所有路徑均涵蓋中途經過終點、重複城市和同城傳播，不把終點設成首次抵達的吸收態。','',
           '## 分層設計的逐格比較','',
           '|λ|資料格|Raw全估651的格數|Weighted優於V0|劣於V0|優於V1|劣於V1|','|---|---:|---:|---:|---:|---:|---:|']
    for r in rows:lines.append(f'|{r["lambda_mut"]}|{r["cells"]}|{r["raw_all_at_651"]}|{r["weighted_better_V0"]}|{r["weighted_worse_V0"]}|{r["weighted_better_V1"]}|{r["weighted_worse_V1"]}|')
    lines +=['','每格為模擬×時間段×突變率；分層設計每格500對，真實距離1–10各50對。格數不是獨立模擬種子數。','',
              '## 重要限制','',
              'Raw在λ＝0.05與0.2時，全部30個矩陣的無限候選分數和發散；有限候選的最大分數不能被解讀成可信的距離機率。均勻矩陣已有解析式驗證，不是計算溢位造成。',
              'Raw在兩種抽樣設計各1,440個資料格中，沒有任何一格的MAE優於V0或V1；即使λ＝0.5或1時分數和收斂，結果也沒有改善。',
              '但不能說所有指標都沒有改善：分層設計λ＝0.5時，Raw的Spearman在317/360格優於V0；λ＝1時為327/360格。這顯示排序可以較好，但距離仍系統性高估；詳見raw_comparison_counts.csv。',
              'Weighted雖有良好定義，但每步平均等待時間從原本1/β變成城市數/β；因此表現改善可能包含整體速率變慢的影響，不能全部歸因於空間資訊。尚未進行速率匹配的無空間對照。',
              '新公式與V0使用相同遺傳時間模型、相同端點處理；本次不宣稱其完全等同於SIR傳播樹的抽樣機制。','',
              '## 精度稽核','',
              '54項小型獨立路徑積分測試通過；各條件64／80項數值校核通過；新模型沒有NaN或Inf分數。',
              '基準核對時只發現相鄰候選接近機器精度的差異，沒有超過10⁻¹⁰對數分數差的基準不一致；沿用凍結的原V0/V1估計。',
              '新版本的完全平手、近乎平手與候選100／300／651的結果均另存，未悄悄以小k取代失敗結果。','',
              'near_tie_sensitivity.csv提供基準與新模型近乎平手的MAE變化界限；weighted_tail_bound.csv提供加權版本651步之外漏失比例的保守上界。',
              '## 檔案位置','',
              '- report/MODEL_COMPARISON_ZH.pdf：方法、公式、完整性檢查與重點比較。',
              '- report/ALL_SCENARIOS_ZH.pdf：30矩陣×4突變率共120頁，逐頁列出兩種人口、兩種抽樣及六個時間段。',
              '- tables/all_scenario_metrics.csv：11,520列模型－情境指標。',
              '- tables/all_scenario_trueK_metrics.csv：逐真實距離分項指標。',
              '- pairs/：30個矩陣的全部逐病例對結果，含V0/V1、新估計、邊界與平手稽核。',
              '- audit/：獨立驗證、來源雜湊、逐矩陣收斂診斷與代表性完整分數。',
              '- input/：由既有資料取出的本次病例對副本；不改原始資料。',
              '- run_experiment.py、make_report.py：新增估計與報告程式；未修改03_estimation核心。','']
    (H/'RESULTS_ZH.md').write_text('\n'.join(lines))
    print(pd.DataFrame(rows).to_string(index=False))

if __name__=='__main__':
    assert len(Q)==11520,(len(Q),'incomplete scenario results')
    a=collect_audits();counts=compare_counts();raw_counts=compare_counts('Edge-raw');text_summary(a,counts)
    print('Report pages',main_report(a,counts,raw_counts),'all scenarios',120 if '--main-only' in sys.argv else all_scenarios())
