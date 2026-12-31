"""Plot the final far-wake profile from the archived velocities without further smoothing."""
import argparse
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw
from render import W, H, label, INK, MUTED, RULE, BLUE, ACCENT

# Mean over the last 30 columns for each horizontal row. Each value is u/U.
def read_profiles(folder):
    with np.load(folder/'tables'/'fields.npz') as fields:
        x, z = fields['x_center'], fields['z_center']
        assert np.isclose(fields['time'][-1], 9.) and (x >= 1.5).sum() == 30 and len(z) == 20
        profiles = {'z':z}
        for method in 'CD':
            for label_ in ('zero', 'visc'):
                key = method+'_'+label_
                u = fields['u_'+key]
                np.testing.assert_allclose(u[:, :, x >= 1].mean(axis=1), 1., rtol=0., atol=1.e-11)
                profiles[key] = u[-1][:, x >= 1.5].mean(axis=1)
            profiles[method] = profiles[method+'_visc'] - profiles[method+'_zero']
            assert abs(profiles[method].sum()) < 1.e-11
    return profiles


def chart(p):
    scale = 2
    im = Image.new('RGB', (scale*W, scale*H), 'white')
    d = ImageDraw.Draw(im)

    def text(x, y, s, size=23, color=INK, bold=False, anchor='lm'):
        label(d, x*scale, y*scale, s, size*scale, color, bold, anchor)

    def line(coords, color, width=1):
        d.line([(round(x*scale), round(y*scale)) for x,y in coords],
               fill=color, width=width*scale, joint='curve')

    def marker(x, y, color, second):
        a, b, r = round(x*scale), round(y*scale), 5*scale
        if second:
            d.rectangle((a-r,b-r,a+r,b+r), fill='white', outline=color, width=scale*2)
        else:
            d.ellipse((a-r,b-r,a+r,b+r), fill=color)

    text(48, 49, '远尾流水平速度剖面', 43, bold=True)
    text(583, 51, '在每个高度沿 1.5 ≤ x/H < 3 取平均', 26, MUTED)
    text(1872, 49, 'tU/H = 9.000', 36, bold=True, anchor='rm')
    line([(48,94),(1872,94)], INK, 3)
    z = p['z']
    band = (z >= .35) & (z < .55)
    top, base, span = 234, 823, 503
    def height(val):
        return base-(base-top)*val

    for k, (left, title, keys) in enumerate([
            (111, 'C    完整 Curl-Flow', ('C_zero','C_visc')),
            (735, 'D    直接插值面速度', ('D_zero','D_visc')),
            (1359, '有黏减无黏    Δu / U', ('C', 'D'))]):
        diff = k == 2
        ticks = [-.09, -.06, -.03, 0., .03, .06] if diff else [.6, .8, 1., 1.2, 1.4]
        colors = (ACCENT, '#8B4776') if diff else (BLUE, '#CE5217')
        names = ('C 组','D 组') if diff else ('ν = 0', 'ν = 0.0006')
        def abscissa(val):
            return left+span*(val-ticks[0])/(ticks[-1]-ticks[0])
        text(left+span/2, 138, title, 30, INK, True, 'mm')
        for j,(name,color) in enumerate(zip(names,colors)):
            x = left+(84 if diff else 47)+j*212
            line([(x,191),(x+46,191)], color, 3)
            marker(x+23,191,color,j)
            text(x+56,191,name,23,color,True)
        d.rectangle((left*scale, height(.55)*scale, (left+span)*scale, height(.35)*scale),
                    fill='#E4F2F4')
        text(left-19, top-33, 'z/H', 21, MUTED, True, 'rm')
        for tick in [0.,.2,.4,.6,.8,1.]:
            y = height(tick)
            line([(left,y),(left+span,y)], '#CCDAE3')
            text(left-14, y, f'{tick:.1f}', 20, MUTED, False, 'rm')
        for tick in ticks:
            x = abscissa(tick)
            zero = tick == (0. if diff else 1.)
            line([(x,top),(x,base)], '#6E8496' if zero else '#D0DBE4', 2 if zero else 1)
            text(x, base+29, f'{tick:.2f}' if diff else f'{tick:.1f}', 21, MUTED, zero, 'mm')
        line([(left,top),(left,base),(left+span,base)], MUTED, 2)
        for j, (key, color) in enumerate(zip(keys, colors)):
            assert np.all((ticks[0] <= p[key]) & (p[key] <= ticks[-1]))
            pts = list(zip(abscissa(p[key]),height(z)))
            line(pts, color, 3)
            for x,y in pts:
                marker(x, y, color, j)
        text(left+span/2, 899, 'Δu / U' if diff else 'u / U', 25, INK, True, 'mm')
        a,b = [p[key][band].mean() for key in keys]
        s = f'C  {a:+.3f}      D  {b:+.3f}' if diff else f'无黏  {a:.3f}      有黏  {b:.3f}'
        text(left+span/2, 954, s, 26, ACCENT, True, 'mm')
    line([(48,1000),(1872,1000)], RULE, 2)
    text(48,1040,'浅色带为 0.35 ≤ z/H < 0.55，下方列出带内均值。每条速度剖面沿全高的平均值均为 1。',23,MUTED)
    text(1872,1040,'MAC-IMPM    /    自由滑移    /    60 × 20',21,MUTED,True,'rm')
    return im.resize((W,H), Image.Resampling.LANCZOS)


def export(folder):
    p = read_profiles(folder)
    np.savetxt(folder/'tables'/'profile.csv', np.column_stack(list(p.values())), delimiter=',',
               header='z_over_H,u_C_zero,u_C_visc,du_C,u_D_zero,u_D_visc,du_D', comments='')
    (folder/'velocity').mkdir(exist_ok=True)
    chart(p).save(folder/'velocity'/'profile.png')
    print('Saved', folder/'velocity'/'profile.png')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    export(parser.parse_args().out)
