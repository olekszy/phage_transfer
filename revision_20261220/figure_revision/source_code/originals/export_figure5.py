"""Native vector PDF assembly and lossless Level-3 EPS using original geometry."""
from pathlib import Path
import base64,zlib,math,json
from PIL import Image
import fitz
def finish_exports(root,panel_paths):
    root=Path(root);png=root/'figures/Figure_5.png'
    im=Image.open(png).convert('RGB');width,height=im.size;scale=72/600
    inner=6000;label_margin=360;gap=170;top=140
    sizes=[]
    for path,target in zip(panel_paths,[inner,round(inner*.8),inner]):
        with Image.open(path) as p:sizes.append((target,round(p.height*target/p.width)))
    ys=[top,top+sizes[0][1]+gap,top+sizes[0][1]+gap+sizes[1][1]+gap]
    xs=[label_margin,label_margin+(inner-sizes[1][0])//2,label_margin]
    doc=fitz.open();page=doc.new_page(width=width*scale,height=height*scale)
    records=[]
    for path,x,y,(w,h),letter in zip(panel_paths,xs,ys,sizes,'ABC'):
        rect=fitz.Rect(x*scale,y*scale,(x+w)*scale,(y+h)*scale)
        with fitz.open(Path(path).with_suffix('.pdf')) as source:page.show_pdf_page(rect,source,0,keep_proportion=False)
        records.append({'panel':letter,'source':str(Path(path).with_suffix('.pdf').relative_to(root)),'rectangle_points':list(rect)})
    fontfile=Path('/System/Library/Fonts/Supplemental/Arial Bold.ttf')
    assert fontfile.exists(),'Arial Bold is required for original-style panel lettering'
    page.insert_font(fontname='PanelArialBold',fontfile=str(fontfile))
    fs=max(64,round(inner*.018));dx=int(fs*.9);dy=int(fs*.10)
    for x,y,letter in zip(xs,ys,'ABC'):
        page.insert_text(((x-dx)*scale,(y+dy+fs)*scale),letter,fontname='PanelArialBold',fontsize=fs*scale,color=(0,0,0))
    doc.save(root/'figures/Figure_5.pdf',garbage=4,deflate=True)
    pix=page.get_pixmap(dpi=600,alpha=False)
    im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
    im.save(png,dpi=(600,600))
    im.save(root/'figures/Figure_5.tiff',dpi=(600,600),compression='tiff_lzw')
    wp,hp=page.rect.width,page.rect.height
    width,height=im.size
    doc.close()
    # EPS retains every source pixel; no JPEG compression or colour reduction.
    header=(f'%!PS-Adobe-3.0 EPSF-3.0\n%%BoundingBox: 0 0 {math.ceil(wp)} {math.ceil(hp)}\n'
      f'%%HiResBoundingBox: 0 0 {wp:.6f} {hp:.6f}\n%%LanguageLevel: 3\n%%EndComments\n'
      f'gsave\n{wp:.6f} {hp:.6f} scale\n/DeviceRGB setcolorspace\n'
      f'<< /ImageType 1 /Width {width} /Height {height} /BitsPerComponent 8\n'
      f'/Decode [0 1 0 1 0 1] /ImageMatrix [{width} 0 0 -{height} 0 {height}]\n'
      '/DataSource currentfile /ASCII85Decode filter /FlateDecode filter >> image\n').encode()
    pixels=im.tobytes();compressed=zlib.compress(pixels,9);encoded=base64.a85encode(compressed,wrapcol=100)
    assert zlib.decompress(base64.a85decode(encoded))==pixels
    (root/'figures/Figure_5.eps').write_bytes(header+encoded+b'\n~>\ngrestore\nshowpage\n%%EOF\n')
    (root/'validation/Figure5_export_record.json').write_text(json.dumps({'native_vector_PDF':True,'layout':'Original PIL panel dimensions and placements retained','panels':records,'EPS':'Level 3, lossless Flate/ASCII85, 600 dpi','EPS_roundtrip_pixels_equal':True},indent=2)+'\n')
