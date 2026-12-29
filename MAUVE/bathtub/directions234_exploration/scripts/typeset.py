"""Adapted from direction1_consolidation/scripts/typeset.py. Turn each Markdown source into the corresponding PDF with Pandoc and Tectonic."""
from pathlib import Path
import re, subprocess, shutil, sys, os
ROOT=Path(__file__).resolve().parents[1]
PREAMBLE=r"""\documentclass[11pt,a4paper]{article}
\usepackage[top=23mm,bottom=22mm,left=23mm,right=23mm,headheight=15pt,headsep=8mm]{geometry}
\usepackage{amsmath,amssymb}
\usepackage{newtxtext}
\usepackage{graphicx,booktabs,array,xcolor,fancyhdr,titlesec}
\usepackage{hyperref}
\definecolor{ink}{HTML}{152D42}
\definecolor{teal}{HTML}{006761}
\definecolor{muted}{HTML}{526A7D}
\definecolor{rule}{HTML}{C4D2D6}
\hypersetup{colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={DOCUMENTTITLE},pdfauthor={MAUVE | Gas cycle research}}
\setlength{\parindent}{0pt}
\setlength{\parskip}{7pt plus 1pt}
\setlength{\emergencystretch}{1.4em}
\renewcommand{\baselinestretch}{1.18}
\setcounter{secnumdepth}{0}
\titleformat{\section}{\raggedright\sffamily\bfseries\color{ink}\fontsize{21}{24}\selectfont}{}{0em}{}
\titleformat{\subsection}{\raggedright\sffamily\bfseries\color{ink}\fontsize{16}{19}\selectfont}{}{0em}{}
\titleformat{\subsubsection}{\raggedright\sffamily\bfseries\color{teal}\fontsize{12.2}{14.2}\selectfont}{}{0em}{}
\titlespacing*{\section}{0pt}{0pt}{6pt}
\titlespacing*{\subsection}{0pt}{7pt}{5pt}
\titlespacing*{\subsubsection}{0pt}{7pt}{1pt}
\newcommand{\tightlist}{\setlength{\itemsep}{1pt}\setlength{\parskip}{1pt}}
\newcommand{\notegraphic}[2]{\par\begingroup\centering\includegraphics[width=#1\linewidth]{#2}\par\endgroup}
\newcommand{\shortcaption}[1]{\par{\small\color{muted}#1\par}\vspace{1pt}}
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\sffamily\bfseries\small\color{teal}MAUVE\enspace /\enspace GAS CYCLE}
\fancyhead[R]{\sffamily\small\color{muted}RUNNINGTITLE}
\fancyfoot[L]{\sffamily\small\color{muted}Research note\quad /\quad 29 December 2026}
\fancyfoot[R]{\sffamily\bfseries\small\color{ink}\thepage}
\renewcommand{\headrule}{\hbox to\headwidth{\color{teal}\leaders\hrule height .75pt\hfill}}
\renewcommand{\footrule}{\hbox to\headwidth{\color{rule}\leaders\hrule height .4pt\hfill}}
\raggedbottom
\begin{document}
\color{ink}
"""
def convert(md):
    return subprocess.run(['pandoc','-f','markdown-implicit_figures-raw_tex+tex_math_dollars',
        '-t','latex','--wrap=none'],input=md,text=True,capture_output=True,check=True).stdout.strip()

def table(match):
    lines=[x.strip().strip('|').split('|') for x in match[0].strip().splitlines()]
    align=''.join('r' if x.strip().endswith(':') else 'l' for x in lines[1])
    parts=[v.strip() for row in lines[:1]+lines[2:] for v in row]
    cells=iter(convert('\n\n'.join(parts)).split('\n\n'))
    tex=[r'\par\begingroup\small\renewcommand{\arraystretch}{1.16}\setlength{\tabcolsep}{3.3pt}',
        r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+align+r'@{}}\toprule']
    for j in range(len(lines)-1):
        row=[next(cells) for _ in align]
        if not j: row=[r'\textbf{'+v+'}' for v in row]
        tex.append(' & '.join(row)+r' \\')
        if j==0: tex.append(r'\midrule')
    assert next(cells,None) is None
    return '\n'.join(tex+[r'\bottomrule\end{tabular*}\par\endgroup'])

def page(source):
    def substitute(m):
        raw=m[0].strip()
        if raw.startswith('|'): return table(m)
        if raw.startswith('!['):
            name=re.search(r'\((figures/.*)\.png\)',raw)[1]
            width=.98
            return r'\notegraphic{'+str(width)+'}{'+name+'.pdf}'
        return r'\shortcaption{'+convert(raw)+'}'
    pattern=r'(?m)(?:^\|.*\|[ \t]*(?:\n|$))+|^!\[.*\]\(figures/.*\.png\)[ \t]*$|^\*\*Figure \d+\..*$'
    chunks=[]
    last=0
    for m in re.finditer(pattern,source):
        chunks.extend([convert(source[last:m.start()]),substitute(m)])
        last=m.end()
    chunks.append(convert(source[last:]))
    return '\n\n'.join(chunks)

def build(name):
    folder=ROOT if name=="SYNTHESIS" else ROOT/name
    source=(folder/(name+'.md')).read_text()
    pages=source.replace('../figures/','figures/').split('<!-- page -->')
    heading=source.splitlines()[0].lstrip('# ')
    pre=PREAMBLE.replace('DOCUMENTTITLE',heading)
    title={'direction2':'02   /   MOLECULAR SUPPLY','direction3':'03   /   RESOLVED INVERSION',
           'direction4':'04   /   INTEGRATED INVERSION','SYNTHESIS':'02–04   /   PI SYNTHESIS'}[name]
    pre=pre.replace('RUNNINGTITLE',title)
    tex=pre+'\n\\newpage\n'.join(page(p) for p in pages)+'\n\\end{document}\n'
    build=Path(os.environ['D234_TEMP'])/'typeset'
    build.mkdir(parents=True,exist_ok=True)
    shutil.copytree(ROOT/'figures',build/'figures',dirs_exist_ok=True,ignore=shutil.ignore_patterns('*.png'))
    (build/(name+'.tex')).write_text(tex)
    print(name,len(pages),'designed pages',flush=True)
    subprocess.run(['tectonic','--only-cached','--keep-logs',name+'.tex'],cwd=build,check=True)
    log=(build/(name+'.log')).read_text(errors='replace')
    count=re.search(r'Output written on .*?\((\d+) pages?[,)]',log)
    if not count or int(count[1])!=len(pages) or re.search(r'Overfull .+box|Missing character:',log):
        raise RuntimeError(f'Check pagination, box sizes and glyphs in {build}/{name}.log')
    shutil.copyfile(build/(name+'.pdf'),folder/(name+'.pdf'))

if __name__=='__main__':
    for name in sys.argv[1:] or ['direction2','direction3','direction4','SYNTHESIS']: build(name)
