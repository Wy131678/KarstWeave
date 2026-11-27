"""Offline 3D preview and export for a generated realization."""
from __future__ import annotations

import csv
import json
from html import escape
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import plotly.graph_objects as go
from geology_volume import load_volume


def export_visuals(folder, config):
    folder=Path(folder)
    a=np.load(folder/'network.npz')
    summary=json.loads((folder/'summary.json').read_text(encoding='utf-8'))
    xyz=a['xyz'];pair=a['edge_nodes'];selected=a['selected_edges']
    q=np.abs(a['flow_m3_s']);radius=a['final_radius_m']
    fig=go.Figure()
    # Candidate edges are sampled only for orientation context, never used as
    # the visible generated centerline.
    rng=np.random.default_rng(42)
    sample=rng.choice(len(pair),size=min(700,len(pair)),replace=False)
    cx=[];cy=[];cz=[]
    for edge in sample:
        u,v=pair[edge]
        cx.extend((xyz[u,0],xyz[v,0],None))
        cy.extend((xyz[u,1],xyz[v,1],None))
        cz.extend((xyz[u,2],xyz[v,2],None))
    fig.add_trace(go.Scatter3d(x=cx,y=cy,z=cz,mode='lines',name='Sampled candidate edges',
        visible='legendonly',line=dict(color='rgba(100,120,140,0.25)',width=1),hoverinfo='skip'))
    colormap=plt.get_cmap('viridis')
    qvals=np.log10(np.maximum(q[selected],1e-13)) if len(selected) else np.array([])
    qmin=float(np.quantile(qvals,.05)) if len(selected) else -10
    qmax=float(np.quantile(qvals,.95)) if len(selected) else -5
    for edge in selected:
        u,v=pair[edge]
        value=(np.log10(max(q[edge],1e-13))-qmin)/max(qmax-qmin,1e-12)
        rgb=colormap(np.clip(value,0,1))
        color=f'rgb({int(rgb[0]*255)},{int(rgb[1]*255)},{int(rgb[2]*255)})'
        fig.add_trace(go.Scatter3d(x=[xyz[u,0],xyz[v,0]],y=[xyz[u,1],xyz[v,1]],
            z=[xyz[u,2],xyz[v,2]],mode='lines',showlegend=False,
            line=dict(color=color,width=float(np.clip(2+240*radius[edge],2,7))),
            hovertemplate=(f'Candidate edge {edge}<br>Final flow |Q| = {q[edge]:.3e} m³/s'
                           f'<br>Effective throat radius = {radius[edge]*1000:.2f} mm<extra></extra>')))
    for nodes,name,color in ((a['inlet_nodes'],'Inlet','#2676b8'),(a['outlet_nodes'],'Outlet','#c75c51')):
        points=xyz[nodes]
        fig.add_trace(go.Scatter3d(x=points[:,0],y=points[:,1],z=points[:,2],
            mode='markers+text',text=[f'{name} {i+1}' for i in range(len(nodes))],
            textposition='top center',name=name,marker=dict(color=color,size=6)))
    extent=np.asarray(config['domain']['extent_m'],float)
    volume=load_volume(config['geology'].get('volume',{}),extent)
    volume_indices=[]
    if volume is not None:
        palette=['#a4b2bd','#d7ad5b','#6b9ec1','#86b68a','#bd83a9','#c9786d']
        random=np.random.default_rng(1503)
        visible_codes=[code for code in sorted(volume['present'])
                       if volume['units'][str(code)]['karstifiable']]
        for j,code in enumerate(visible_codes):
            indices=np.argwhere(volume['codes']==code)
            if not len(indices):continue
            if len(indices)>2200:indices=indices[random.choice(len(indices),2200,replace=False)]
            centers=volume['origin']+(indices+.5)*volume['spacing']
            label=volume['units'][str(code)].get('name',f'Lithology {code}')
            volume_indices.append(len(fig.data))
            fig.add_trace(go.Scatter3d(x=centers[:,0],y=centers[:,1],z=centers[:,2],
                mode='markers',name=f'Unit {code}: {label}',visible='legendonly',
                marker=dict(size=2.3,color=palette[j%len(palette)],opacity=.14),
                hovertemplate=f'Unit {code}: {label}<extra></extra>'))
    x=np.linspace(0,extent[0],12);y=np.linspace(0,extent[1],12);xx,yy=np.meshgrid(x,y)
    bed=config['geology']['bedding']
    zz=float(bed['intercept_m'])+float(bed['slope_x'])*xx+float(bed['slope_y'])*yy
    zz=np.where((zz>=0)&(zz<=extent[2]),zz,np.nan)
    plane_indices=[]
    if config['geology'].get('volume',{}).get('use_analytic_guides',True):
        plane_indices.append(len(fig.data))
        fig.add_trace(go.Surface(x=xx,y=yy,z=zz,showscale=False,opacity=.19,
            colorscale=[[0,'#d6a849'],[1,'#d6a849']],name='Bedding plane',visible='legendonly',showlegend=True,
            hoverinfo='skip'))
    joint=config['geology']['joint'];x=np.linspace(0,extent[0],12);z=np.linspace(0,extent[2],12)
    xx,zz=np.meshgrid(x,z)
    yy=float(joint['intercept_m'])+float(joint['slope_x'])*xx+float(joint['slope_z'])*zz
    yy=np.where((yy>=0)&(yy<=extent[1]),yy,np.nan)
    if config['geology'].get('volume',{}).get('use_analytic_guides',True):
        plane_indices.append(len(fig.data))
        fig.add_trace(go.Surface(x=xx,y=yy,z=zz,showscale=False,opacity=.16,
            colorscale=[[0,'#63b4b3'],[1,'#63b4b3']],name='Joint plane',visible='legendonly',showlegend=True,
            hoverinfo='skip'))
    geology_indices=volume_indices+plane_indices
    fig.update_layout(title=None,
        scene=dict(xaxis_title='x / m',yaxis_title='y / m',zaxis_title='z / m',
                   xaxis=dict(range=[0,extent[0]]),yaxis=dict(range=[0,extent[1]]),
                   zaxis=dict(range=[0,extent[2]]),aspectmode='data'),
        margin=dict(l=0,r=0,t=70,b=0),height=660,
        updatemenus=([dict(type='buttons',direction='right',x=.0,y=1.08,
            buttons=[dict(label='Show geology',method='restyle',args=[{'visible':[True]*len(geology_indices)},geology_indices]),
                     dict(label='Hide geology',method='restyle',args=[{'visible':['legendonly']*len(geology_indices)},geology_indices])])]
            if geology_indices else []))
    shares=np.asarray(summary['final_shares'])
    heat=go.Figure(go.Heatmap(z=shares,x=[f'Outlet {i+1}' for i in range(shares.shape[1])],
        y=[f'Inlet {i+1}' for i in range(shares.shape[0])],zmin=0,zmax=1,
        colorscale='YlGnBu',text=np.round(shares,3),texttemplate='%{text}',
        colorbar=dict(title='Fraction')))
    heat.update_layout(title='Final inlet-to-outlet flow fractions',height=370,margin=dict(l=75,r=30,t=50,b=50))
    body=fig.to_html(full_html=False,include_plotlyjs=True,config={'responsive':True})
    heatbody=heat.to_html(full_html=False,include_plotlyjs=False,config={'responsive':True})
    meta=(f'<p>Candidate nodes: {summary["candidate_nodes"]} · Candidate edges: {summary["candidate_edges"]} · '
          f'Centerline edges: {summary["selected_network"]["edges"]} · '
          f'Connected components: {summary["selected_network"]["components"]} · '
          f'Independent cycles: {summary["selected_network"]["cycles"]}</p>')
    if volume is not None:
        meta+=(f'<p>Lithology grid: {escape(volume["path"].name)} · Candidate edges excluded by lithology: '
               f'{summary["geology_volume"]["filtered_candidate_edges"]} · '
               f'Centerline edge counts by lithology: {summary["selected_edge_unit_counts"]}</p>')
    html=f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><title>KarstWeave Results</title>
<style>body{{font-family:Arial,sans-serif;background:#f4f7fa;color:#193349;margin:0}}
main{{max-width:1200px;margin:auto;padding:20px}}section{{background:white;border-radius:12px;padding:16px;margin:15px 0;box-shadow:0 2px 12px #d7e0e7}}
h1{{margin:4px 0 8px}}.small{{color:#657482}}pre{{white-space:pre-wrap}}</style></head><body><main>
<h1>3D Karst Conduit Centerlines</h1><p class="small">Centerlines are extracted after coupled flow and dissolution updates. Line widths are for visualization only.</p>
<section>{meta}{body}</section><section>{heatbody}</section></main></body></html>'''
    (folder/'interactive_3d.html').write_text(html,encoding='utf-8')
    image=plt.figure(figsize=(10,7),dpi=180);ax=image.add_subplot(111,projection='3d')
    for edge in selected:
        u,v=pair[edge];value=(np.log10(max(q[edge],1e-13))-qmin)/max(qmax-qmin,1e-12)
        ax.plot([xyz[u,0],xyz[v,0]],[xyz[u,1],xyz[v,1]],[xyz[u,2],xyz[v,2]],
                color=colormap(np.clip(value,0,1)),lw=1.6)
    for nodes,color in ((a['inlet_nodes'],'#2676b8'),(a['outlet_nodes'],'#c75c51')):
        points=xyz[nodes];ax.scatter(points[:,0],points[:,1],points[:,2],c=color,s=35)
    ax.set(xlabel='x / m',ylabel='y / m',zlabel='z / m',xlim=(0,extent[0]),ylim=(0,extent[1]),zlim=(0,extent[2]))
    ax.set_box_aspect(extent);ax.view_init(elev=23,azim=-60)
    image.tight_layout();image.savefig(folder/'network_3d.png');plt.close(image)
    with (folder/'centerline_edges.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['edge_id','x1_m','y1_m','z1_m','x2_m','y2_m','z2_m',
                         'flow_m3_s','effective_radius_m','unit_code',
                         'hydraulic_factor','dissolution_factor'])
        for edge in selected:
            u,v=pair[edge]
            writer.writerow([int(edge),*xyz[u].tolist(),*xyz[v].tolist(),
                             float(a['flow_m3_s'][edge]),float(radius[edge]),
                             int(a['edge_unit_code'][edge]),
                             float(a['edge_hydraulic_factor'][edge]),
                             float(a['edge_dissolution_factor'][edge])])
    return folder/'interactive_3d.html'
