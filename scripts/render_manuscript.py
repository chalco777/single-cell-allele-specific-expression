"""Render the manuscript and existing figures; change no presentation files."""
import html,re
from pathlib import Path
from xml.etree import ElementTree as ET
import markdown
from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Image,KeepTogether,Paragraph,Preformatted,SimpleDocTemplate,Spacer,Table,TableStyle
ROOT=Path(__file__).resolve().parents[1];DOC=ROOT/"docs/manuscript"
WIDTH=letter[0]-100
def font_setup():
    roots=[Path("/System/Library/Fonts/Supplemental"),Path("/usr/share/fonts/truetype/dejavu")]
    choices=[("Arial.ttf","Arial Bold.ttf","Arial Italic.ttf"),("DejaVuSans.ttf","DejaVuSans-Bold.ttf","DejaVuSans-Oblique.ttf")]
    for root,names in zip(roots,choices):
        if all((root/n).exists() for n in names):
            for label,n in zip(["Body","Body-Bold","Body-Italic"],names):pdfmetrics.registerFont(TTFont(label,str(root/n)))
            pdfmetrics.registerFontFamily("Body",normal="Body",bold="Body-Bold",italic="Body-Italic",boldItalic="Body-Bold")
            return "Body"
    import matplotlib
    root=Path(matplotlib.get_data_path())/"fonts/ttf"
    for label,n in [("Body","DejaVuSans.ttf"),("Body-Bold","DejaVuSans-Bold.ttf"),("Body-Italic","DejaVuSans-Oblique.ttf")]:
        pdfmetrics.registerFont(TTFont(label,str(root/n)))
    pdfmetrics.registerFontFamily("Body",normal="Body",bold="Body-Bold",italic="Body-Italic",boldItalic="Body-Bold")
    return "Body"
def inline(e):
    result=html.escape(e.text or "")
    for c in e:
        inner=inline(c)
        if c.tag in ("strong","b"):result+="<b>"+inner+"</b>"
        elif c.tag in ("em","i"):result+="<i>"+inner+"</i>"
        elif c.tag=="a":
            url=c.attrib["href"]
            if url.startswith(("https://","http://")):result+='<a href="'+html.escape(url,quote=True)+'" color="#245c78">'+inner+"</a>"
            else:result+=inner
        elif c.tag=="br":result+="<br/>"
        else:result+=inner
        result+=html.escape(c.tail or "")
    return result
def main():
    font=font_setup()
    styles={
      "body":ParagraphStyle("body",fontName=font,fontSize=9.5,leading=13.7,spaceAfter=8,allowWidows=0,allowOrphans=0),
      "title":ParagraphStyle("title",fontName=font+"-Bold",fontSize=19,leading=24,spaceAfter=14,keepWithNext=True),
      "h2":ParagraphStyle("h2",fontName=font+"-Bold",fontSize=14,leading=18,spaceBefore=15,spaceAfter=8,keepWithNext=True),
      "h3":ParagraphStyle("h3",fontName=font+"-Bold",fontSize=11,leading=15,spaceBefore=12,spaceAfter=7,keepWithNext=True),
      "caption":ParagraphStyle("caption",fontName=font,fontSize=8.5,leading=11.5,spaceAfter=12),
      "table":ParagraphStyle("table",fontName=font,fontSize=7.7,leading=10),
      "code":ParagraphStyle("code",fontName="Courier",fontSize=7.4,leading=10,spaceAfter=9),
    }
    root=ET.fromstring("<document>"+markdown.markdown((DOC/"manuscript.md").read_text(),extensions=["tables","fenced_code"])+"</document>")
    story=[];elements=list(root);i=0
    while i<len(elements):
        e=elements[i];text="".join(e.itertext())
        if e.tag in ("h1","h2","h3"):story.append(Paragraph(inline(e),styles["title" if e.tag=="h1" else e.tag]))
        elif e.tag=="pre":
            lines=text.splitlines()
            wrapped=[]
            import textwrap
            for line in lines:wrapped.extend(textwrap.wrap(line,105,replace_whitespace=False,drop_whitespace=False) or [""])
            story.append(Preformatted("\n".join(wrapped),styles["code"]))
        elif e.tag=="table":
            rows=[[Paragraph(inline(c),styles["table"]) for c in r] for r in e.findall(".//tr")]
            n=len(rows[0]);widths={3:[110,165,WIDTH-275],4:[130,100,150,WIDTH-380]}.get(n,[WIDTH/n]*n)
            tab=Table(rows,colWidths=widths,repeatRows=1,hAlign="LEFT")
            tab.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,0),colors.HexColor("#edf2f5")),
                ("VALIGN",(0,0),(-1,-1),"TOP"),("LINEBELOW",(0,0),(-1,0),.6,colors.HexColor("#4d6574")),
                ("LINEBELOW",(0,1),(-1,-1),.25,colors.HexColor("#d4dde2")),
                ("LEFTPADDING",(0,0),(-1,-1),5),("RIGHTPADDING",(0,0),(-1,-1),5),
                ("TOPPADDING",(0,0),(-1,-1),5),("BOTTOMPADDING",(0,0),(-1,-1),5)]))
            story.extend([tab,Spacer(1,10)])
        elif e.tag=="p" and e.find("img") is not None:
            img=e.find("img");path=(DOC/img.attrib["src"]).resolve()
            with PILImage.open(path) as picture:w,h=picture.size
            scale=min(WIDTH/w,350/h);group=[Image(str(path),width=w*scale,height=h*scale)]
            if i+1<len(elements) and "".join(elements[i+1].itertext()).startswith("Figure "):
                i+=1;group.extend([Spacer(1,6),Paragraph(inline(elements[i]),styles["caption"])])
            story.append(KeepTogether(group))
        elif e.tag=="p":
            story.append(Paragraph(inline(e),styles["caption"] if text.startswith("Figure ") else styles["body"]))
        elif e.tag in ("ul","ol"):
            for j,item in enumerate(e,1):story.append(Paragraph((str(j)+". " if e.tag=="ol" else "• ")+inline(item),styles["body"]))
        else:raise ValueError("Unsupported block "+e.tag)
        i+=1
    def footer(canvas,doc):
        canvas.saveState();canvas.setFont(font,7.5);canvas.setFillColor(colors.HexColor("#5b6870"))
        canvas.drawString(50,28,"Adrian Chalco | Modeling allele-specific expression")
        canvas.drawRightString(letter[0]-50,28,str(doc.page));canvas.restoreState()
    doc=SimpleDocTemplate(str(DOC/"manuscript.pdf"),pagesize=letter,leftMargin=50,rightMargin=50,topMargin=46,bottomMargin=46,
        title="Modeling allele-specific expression during single-cell differentiation",author="Adrian Chalco")
    doc.build(story,onFirstPage=footer,onLaterPages=footer)
    print(DOC/"manuscript.pdf")
if __name__=="__main__":main()
