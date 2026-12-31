"""Audit CE14 transport pairs, coverage and wall statistics."""
import argparse
import csv
from html.parser import HTMLParser
from pathlib import Path
import zipfile
import numpy as np
from PIL import Image

from check_ce14 import Data,media
from ce_pair import VIEWS,validate,timeline_chart,render,metrics


def table(path):
    with path.open(encoding='utf8') as file:
        return list(csv.DictReader(file))


def audit(root,c,d):
    html=(root/'index.html').read_text(encoding='utf8')

    class CheckLinks(HTMLParser):
        def handle_starttag(self,tag,attrs):
            for key,val in attrs:
                if key in ('href','src') and not val.startswith('https://doi.org/'):
                    assert (root/val).is_file(),val
    CheckLinks().feed(html)
    assert '$' not in html
    saved=table(root/'metrics.csv')
    import check_ce14
    wall=table(root/'wall_history.csv')
    assert len(wall)==len(c.frames)
    for k,values in enumerate(wall):
        observed=[float(values['C_grid_direct_'+name+'_max']) for name in ('normal','tangent')]
        np.testing.assert_allclose(observed,check_ce14.direct_trace(c,*c.faces(k)),rtol=0,atol=2.e-12)
    assert len(saved)==2
    hist=[]
    summaries=[]
    for row,data in zip(saved,(c,d)):
        records=table(root/f'{data.method}_coverage.csv')
        assert len(records)==len(data.frames)
        assert row['method']==data.method
        assert f"{float(row['St']):.4f}" in html
        assert int(row['guards_total'])==data.probes['guards'][-1]
        assert int(row['guards_100s'])==data.frames['guard'][-1]
        assert int(row['split_total'])==data.probes['split'][-1]
        assert int(row['split_100s'])==data.frames['split'][-1]
        assert int(row['near_100s'])==int(records[-1]['points_within_0p01h'])
        for k,item in enumerate(records):
            frame=data.frames[k]
            assert float(item['t_s'])==frame['t_s']
            x,z,_=data.points(k).astype('f8').T
            count=np.count_nonzero((x-5.5)**2+(z-5.)**2<=(.5+.01*data.h)**2)
            assert count==int(item['points_within_0p01h'])==int(wall[k]['near_'+data.method])
            layer=np.count_nonzero((x-5.5)**2+(z-5.)**2<=(.5+.1*data.h)**2)
            assert layer==int(item['points_within_0p1h'])==int(wall[k]['layer_'+data.method])
            ix=int(np.searchsorted(data.probes['step'],frame['step']))
            last=data.probes[max(0,ix-1)]
            assert int(item['empty_before'])==int(frame['empty']+frame['split']-last['split'])
            assert int(item['empty_after'])==int(frame['empty'])
            assert int(item['guard_events'])==int(frame['guard'])
        values=[{name:(int(value) if value.isdigit() else float(value))
                 for name,value in r.items()} for r in records]
        hist.append(values)
        result=metrics(data,values)
        summaries.append(result)
        for name,value in result.items():
            if name!='method':
                np.testing.assert_allclose(float(row[name]),value,rtol=1.e-11,atol=1.e-14)
    with Image.open(root/'comparison.png') as image:
        assert np.array_equal(image,timeline_chart(c,d,hist,summaries))
    pack=root/'CE14-CD.zip'
    if pack.exists():
        with zipfile.ZipFile(pack) as z:
            assert z.testzip() is None
            for name in ['metrics.csv','comparison.png','wake/movie.mp4','wall/movie.gif']:
                assert z.read(name)==(root/name).read_bytes()
    print('C/D initial state, near-wall counts, split counts, indicators, chart and links passed.')


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('c',type=Path)
    args.add_argument('d',type=Path)
    args.add_argument('folder',type=Path)
    args.add_argument('--fields-ready',action='store_true')
    opt=args.parse_args()
    c,d=[Data(path,partial=opt.fields_ready) for path in (opt.c,opt.d)]
    validate(c,d)
    for view in VIEWS:
        media(c,view,directory=opt.folder/view,paint=lambda i:render(c,d,i,view))
    if not opt.fields_ready:
        audit(opt.folder,c,d)
