"""Optional PDF rebuild. Requires pypandoc_binary 1.17 and typst 0.15.2.
Use bundled Libertinus plus Arial, Microsoft YaHei and Noto Serif SC or
substitute locally available fonts. Run from the repository root.
"""
from pathlib import Path
import re
import subprocess
import sys
import pypandoc
import typst

base=Path(__file__).resolve().parent
pandoc=pypandoc.get_pandoc_path()
preamble=r'''
#set document(title: "TITLE")
#let ink = rgb("#152b40")
#let sea = rgb("#006e71")
#set page(paper: "a4", margin: (x: 22mm, top: 23mm, bottom: 21mm), header: [
  #set text(size:8.5pt, fill:sea, font:("Arial","Microsoft YaHei"))
  #strong[MARKOV RINGS] #h(9pt) / #h(9pt) HEAD #h(1fr) 29 DEC 2026
  #v(-3pt)
  #line(length:100%, stroke:0.6pt+sea)
],footer: [
  #set text(size:8pt, fill: ink, font:("Arial","Microsoft YaHei"))
  #line(length:100%,stroke:0.45pt+rgb("#bcd2d1"))
  #v(-3pt)
  FOOT #h(1fr) #context counter(page).display("1 / 1", both:true)
])
#set text(font: ("Libertinus Serif", "Noto Serif SC","SimSun"), size: SIZEpt, lang:"LANG",fill:ink)
#set par(justify:true, leading: LEADINGem,spacing:0.78em)
#set heading(numbering:none)
#show heading: it => block(above: 1.05em, below:0.68em, sticky:true, [
  #set par(justify:false)
  #set text(font:("Arial","Microsoft YaHei"), weight:"bold",size: (21pt,14pt,11.7pt,10pt).at(calc.min(it.level - 1,3)), fill: if it.level == 1 {ink} else {sea})
  #it.body
])
#show link: set text(fill: sea)
#set table(stroke: (x:none,y:0.35pt+rgb("#a8c4c4")), inset:(x:10pt,y:3pt), fill:(x,y)=>if y==0 {rgb("#e3f3f1")})
#show math.equation.where(block:true): set block(above: 0.78em, below: 0.78em)
#show math.equation.where(block:true): it => layout(size => {
  let w = measure(it,width: 1000pt).width
  if w > size.width { scale(x: size.width/w *100%, y: size.width/w *100%, reflow:true,it) } else { it }
})
#show figure: set block(above:0.9em,below:0.9em)
'''
def build(lang):
    if lang not in ('en','zh'):
        raise ValueError("Use en or zh")
    cn=lang=='zh'
    file=base/('manuscript-zh.md' if cn else 'manuscript.md')
    md=file.read_text('utf8')
    if not cn:
        paper,refs=md.split('## References')
        ap=(base/'affinity.md').read_text('utf8').split('### Source for')[0]
        ap=ap.replace('# Appendix B.', '## Appendix B.').replace('\n## B','\n### B').replace('[Return to the main manuscript](manuscript.md)','')
        refs=refs.replace('See [Appendix B](affinity.md) for attribution and the exact extent of overlap.', '[Full text](https://maciejnowicki-hyperintelligence-eve.com/paper/25540628-yioraen-ii-sharp-bounds-for-entropy-first-passage-times-in-markov-rings-the-wample/).')
        md=paper.strip()+'\n\n'+ap.strip()+'\n\n## References\n'+refs
    md=re.sub(r'(?<!!)\[([^\]]+)\]\((?!https?://)[^)]+\)',r'\1',md)
    md=re.sub(r'\\tag\{([^}]+)\}',r'\\quad\\text{(\1)}',md)
    md=md.replace(r'\qquad', r'\quad')
    md=md.replace(r'\top',r'\mathsf{T}')
    typ=subprocess.run([str(pandoc),'-f','markdown-implicit_figures','-t','typst','--wrap=none'],input=md.encode(),stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
    if typ.stderr:
        print(typ.stderr.decode()[:950].encode('ascii','backslashreplace'))
    text=typ.stdout.decode().replace("\r\n","\n")
    text=re.sub('^<[^>]*>\n','',text,flags=re.M)
    text=re.sub(r'(?m)^#box\(image\("figures.svg".*\n\n([^\n]+)',r'#block(breakable:false)[#image("figures.svg",width:100%)\n\n#text(size:9pt)[\1]]',text)
    text=text.replace('image("figures.svg")', 'image("figures.svg",width:100%)')
    prefix=preamble.replace('TITLE',md.splitlines()[0][2:]).replace('HEAD','绕行电流的三阶累积量' if cn else 'THIRD CURRENT CUMULANT').replace('FOOT','研究稿    /    未经同行评议' if cn else 'RESEARCH DRAFT    /    NOT PEER REVIEWED').replace('SIZE','10.5' if cn else '11').replace('LANG',lang).replace('LEADING','0.78' if cn else '0.54')
    out,warnings=typst.compile_with_warnings((prefix+'\n'+text).encode('utf-8'),root=str(base), timestamp=1798502400)
    if warnings:
        for warning in warnings:
            print(warning)
    file.with_suffix('.pdf').write_bytes(out)
    print(lang, len(out), 'bytes')


if __name__ == '__main__':
    for lang in sys.argv[1:] or ['en', 'zh']:
        build(lang)
