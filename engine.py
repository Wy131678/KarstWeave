"""Three-dimensional flow–dissolution conduit-network generator.

The selected edges are centreline paths supported by the evolved common flow
field. Effective micro-throat radii are not natural cave diameters.
"""
from __future__ import annotations

import argparse
import heapq
import json
import time
from datetime import datetime
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial import Delaunay
from geology_volume import load_volume, lookup_codes, edge_materials

SECONDS_PER_YEAR = 365.25 * 86400.0
RHO_G_OVER_MU = 998.0 * 9.81 / 0.001
SOFTWARE_VERSION = '0.2.0'


def validate(c):
    d = c['domain']; p = c['physics']; e = c['extraction']; r = c['routing']
    extent = np.asarray(d['extent_m'], float); spacing = float(d['spacing_m'])
    if spacing <= 0 or np.any(extent <= 0):
        raise ValueError('Domain dimensions and node spacing must be positive.')
    count = np.rint(extent / spacing).astype(int)
    if np.max(np.abs(count * spacing - extent)) > 1e-6:
        raise ValueError('Each domain dimension must be a whole multiple of the node spacing.')
    nodes = int(np.prod(count + 1))
    max_nodes = int(d.get('max_nodes', 10000))
    if max_nodes < 1:
        raise ValueError('The maximum node count must be positive.')
    if nodes > max_nodes:
        raise ValueError(f'The domain requires {nodes} nodes, exceeding the limit of {max_nodes}. '
                         'Increase the node spacing or the node limit.')
    if float(d['jitter_fraction']) < 0 or float(d['jitter_fraction']) > .5:
        raise ValueError('The node jitter fraction must be between 0 and 0.5.')
    if not 1.4 <= float(d['max_edge_length_factor']) <= 2.5:
        raise ValueError('The maximum candidate edge length factor must be between 1.4 and 2.5.')
    inlet = np.asarray(c['inlets_m'], float); outlet = np.asarray(c['outlets_m'], float)
    if inlet.ndim != 2 or outlet.ndim != 2 or inlet.shape[1] != 3 or outlet.shape[1] != 3:
        raise ValueError('Inlets and outlets must each be a list of x, y, z coordinates.')
    if not 1 <= len(inlet) <= 20 or not 1 <= len(outlet) <= 20:
        raise ValueError('Specify 1 to 20 inlets and 1 to 20 outlets.')
    for title, points in (('Inlet', inlet), ('Outlet', outlet)):
        idx = np.rint(points / spacing)
        if np.max(np.abs(idx * spacing - points)) > 1e-6:
            raise ValueError(f'{title} coordinates must fall on the grid defined by the node spacing.')
        if np.any(points < -1e-8) or np.any(points > extent + 1e-8):
            raise ValueError(f'{title} coordinates must be within the domain.')
    allpoints = np.vstack((inlet, outlet))
    if len(np.unique(allpoints, axis=0)) != len(allpoints):
        raise ValueError('Each inlet and outlet must have unique coordinates.')
    volume = load_volume(c['geology'].get('volume', {}), extent)
    if volume is not None:
        codes = lookup_codes(volume, allpoints)
        for index, code in enumerate(codes):
            if not volume['units'][str(int(code))]['karstifiable']:
                kind = 'Inlet' if index < len(inlet) else 'Outlet'
                raise ValueError(f'{kind} {allpoints[index].tolist()} lies in non-karstifiable unit {int(code)}.')
    if not 1 <= int(c['steps']) <= 1000 or not 1 <= int(c['realizations']) <= 30:
        raise ValueError('Specify 1 to 1000 dissolution steps and 1 to 30 realizations.')
    for key in ('recharge_m3_s', 'reaction_rate_m_s', 'molar_volume_m3_mol',
                'time_step_years', 'background_radius_m'):
        if float(p[key]) <= 0:
            raise ValueError(f'{key} must be positive.')
    if not float(p['inlet_concentration_mol_m3']) < float(p['equilibrium_concentration_mol_m3']):
        raise ValueError('Inlet concentration must be lower than equilibrium concentration.')
    if not 0 <= float(e['minimum_outlet_share']) < 1 or float(e['length_weight_m_inv']) < 0:
        raise ValueError('The extraction threshold must be at least 0 and less than 1. '
                         'The length weight must be nonnegative.')
    if int(r['update_interval']) < 1 or float(r['prior_factor']) <= 0 or float(r['initial_boost']) < 1:
        raise ValueError('Check the priority route update interval, prior factor, and initial boost.')
    return count


def build_graph(c, seed):
    count = validate(c)
    d = c['domain']; g = c['geology']; p = c['physics']
    spacing = float(d['spacing_m']); rng = np.random.default_rng(seed)
    gridshape = tuple(count + 1)
    ijk = np.stack(np.meshgrid(*(np.arange(v) for v in gridshape), indexing='ij'), -1).reshape(-1, 3)
    xyz = ijk.astype(float) * spacing
    interior = np.all((ijk > 0) & (ijk < count), axis=1)
    fixed_points = np.vstack((np.asarray(c['inlets_m'], float),
                              np.asarray(c['outlets_m'], float)))
    fixed_ijk = np.rint(fixed_points / spacing).astype(int)
    interior &= ~np.any(np.all(ijk[:, None, :] == fixed_ijk[None, :, :], axis=2), axis=1)
    xyz[interior] += rng.uniform(-float(d['jitter_fraction']), float(d['jitter_fraction']),
                                 (interior.sum(), 3)) * spacing
    simplices = Delaunay(xyz).simplices
    pair = np.vstack([simplices[:, [i, j]] for i, j in ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))])
    pair.sort(axis=1); pair = np.unique(pair, axis=0)
    chord = np.linalg.norm(xyz[pair[:,1]] - xyz[pair[:,0]], axis=1)
    keep = chord < float(d['max_edge_length_factor']) * spacing
    pair, chord = pair[keep], chord[keep]
    if not len(pair):
        raise RuntimeError('The candidate graph has no edges. Check the maximum edge length factor.')
    volume = load_volume(g.get('volume', {}), d['extent_m'])
    if volume is None:
        material = dict(allowed=np.ones(len(pair), bool),
                        hydraulic=np.ones(len(pair)), dissolution=np.ones(len(pair)),
                        radius=np.ones(len(pair)), route=np.ones(len(pair)),
                        edge_code=np.full(len(pair), -1, np.int32),
                        node_code=np.full(len(xyz), -1, np.int32))
    else:
        material = edge_materials(volume, xyz, pair, chord)
    raw_edges = len(pair)
    keep = material['allowed']
    pair, chord = pair[keep], chord[keep]
    for key in ('hydraulic', 'dissolution', 'radius', 'route', 'edge_code'):
        material[key] = material[key][keep]
    if not len(pair):
        raise RuntimeError('No candidate edges remain after applying the lithology mask.')
    # A blocked formation can create isolated components.  Retain only
    # components with an outlet; reject any inlet separated from all outlets.
    graph = nx.Graph(); graph.add_nodes_from(range(len(xyz))); graph.add_edges_from(pair)
    lookup = {tuple(v): i for i, v in enumerate(ijk)}
    fixed_ids = np.array([lookup[tuple(v)] for v in fixed_ijk], dtype=int)
    outlet_ids = set(map(int, fixed_ids[len(c['inlets_m']):]))
    active = np.zeros(len(xyz), bool)
    for component in nx.connected_components(graph):
        if component & outlet_ids:
            active[list(component)] = True
    if not np.all(active[fixed_ids[:len(c['inlets_m'])]]):
        raise RuntimeError('Some inlets cannot reach an outlet after lithology masking. '
                           'Check the lithology, inlet and outlet locations, and node spacing.')
    valid_edges = active[pair[:, 0]] & active[pair[:, 1]]
    pair, chord = pair[valid_edges], chord[valid_edges]
    for key in ('hydraulic', 'dissolution', 'radius', 'route', 'edge_code'):
        material[key] = material[key][valid_edges]
    remap = np.full(len(xyz), -1, dtype=int)
    remap[active] = np.arange(np.count_nonzero(active))
    pair = remap[pair]
    xyz = xyz[active]
    material['node_code'] = material['node_code'][active]
    mid = .5 * (xyz[pair[:,0]] + xyz[pair[:,1]])
    hetero = gaussian_filter(rng.normal(size=gridshape), float(g['heterogeneity_smoothing_cells']))
    hetero /= max(float(hetero.std()), 1e-12)
    # The jittered points retain their original grid indices, even after
    # blocked nodes are removed from the active graph.
    active_ijk = ijk[active]
    h = .5 * (hetero[tuple(active_ijk[pair[:,0]].T)] + hetero[tuple(active_ijk[pair[:,1]].T)])
    bed = g['bedding']; joint = g['joint']
    z_plane = float(bed['intercept_m']) + float(bed['slope_x']) * mid[:,0] + float(bed['slope_y']) * mid[:,1]
    y_plane = float(joint['intercept_m']) + float(joint['slope_x']) * mid[:,0] + float(joint['slope_z']) * mid[:,2]
    guide = (float(bed['strength']) * np.exp(-.5 * ((mid[:,2]-z_plane)/float(bed['width_m']))**2)
             + float(joint['strength']) * np.exp(-.5 * ((mid[:,1]-y_plane)/float(joint['width_m']))**2))
    if not g.get('volume', {}).get('use_analytic_guides', True):
        guide = np.zeros_like(guide)
    radius0 = (float(p['background_radius_m'])
               * np.exp(float(g['heterogeneity_strength']) * h + guide)
               * material['radius'])
    radius0 = np.clip(radius0, float(p['minimum_radius_m']), float(p['maximum_initial_radius_m']))
    def locate(points):
        return np.array([remap[lookup[tuple(np.rint(np.asarray(pt)/spacing).astype(int))]]
                         for pt in points], dtype=int)
    net = dict(xyz=xyz, pair=pair, chord=chord, length=chord.copy(), r0=radius0,
               guide=guide, inlets=locate(c['inlets_m']), outlets=locate(c['outlets_m']),
               extent=np.asarray(d['extent_m'], float),
               hydraulic_factor=material['hydraulic'],
               dissolution_factor=material['dissolution'],
               route_factor=material['route'],
               edge_unit_code=material['edge_code'],
               node_unit_code=material['node_code'],
               geology_filtered_edges=raw_edges-len(pair), geology_volume=volume)
    graph = nx.Graph(); graph.add_nodes_from(range(len(xyz))); graph.add_edges_from(pair)
    for i in net['inlets']:
        if not any(nx.has_path(graph, int(i), int(o)) for o in net['outlets']):
            raise RuntimeError('Some inlets cannot reach an outlet in the candidate graph. '
                               'Increase the maximum candidate edge length factor.')
    return net


def flow_solve(net, area, p):
    u,v = net['pair'].T
    radius2 = area / np.pi
    conductance = (RHO_G_OVER_MU * np.pi * radius2**2
                   * net['hydraulic_factor'] / (8 * net['length']))
    n = len(net['xyz'])
    lap = coo_matrix((np.r_[conductance, conductance, -conductance, -conductance],
                      (np.r_[u,v,u,v], np.r_[u,v,v,u])), shape=(n,n)).tocsr()
    free = np.ones(n,bool); free[net['outlets']] = False
    source = np.zeros(n); source[net['inlets']] = float(p['recharge_m3_s']) / len(net['inlets'])
    head = np.zeros(n); head[free] = spsolve(lap[free][:,free], source[free])
    if not np.all(np.isfinite(head)):
        raise RuntimeError('The hydraulic solver did not converge. The candidate graph may contain isolated nodes.')
    return head, conductance * (head[u]-head[v])


def dissolved_release(net, area, head, flow, p):
    u,v = net['pair'].T; q = np.abs(flow)
    up = np.where(flow>=0,u,v); down = np.where(flow>=0,v,u)
    outgoing = [[] for _ in range(len(head))]
    for edge in np.flatnonzero(q>1e-15): outgoing[int(up[edge])].append(int(edge))
    incoming_q=np.zeros(len(head));incoming_cq=np.zeros(len(head));release=np.zeros(len(q))
    source=np.zeros(len(head));source[net['inlets']] = float(p['recharge_m3_s'])/len(net['inlets'])
    c0=float(p['inlet_concentration_mol_m3']);ceq=float(p['equilibrium_concentration_mol_m3'])
    k=float(p['reaction_rate_m_s']);radius=np.sqrt(area/np.pi)
    for node in np.argsort(-head):
        supplied=incoming_q[node]+source[node]
        if supplied<=1e-15:continue
        cin=(incoming_cq[node]+source[node]*c0)/supplied
        for edge in outgoing[node]:
            cout=ceq-(ceq-cin)*np.exp(-k*net['dissolution_factor'][edge]
                                      *2*np.pi*radius[edge]*net['length'][edge]/q[edge])
            release[edge]=q[edge]*max(cout-cin,0)
            nxt=down[edge];incoming_q[nxt]+=q[edge];incoming_cq[nxt]+=q[edge]*cout
    return release


def capture_shares(net,head,flow):
    u,v=net['pair'].T;q=np.abs(flow);up=np.where(flow>=0,u,v);down=np.where(flow>=0,v,u)
    outgoing=[[] for _ in range(len(head))]
    for edge in np.flatnonzero(q>1e-15):outgoing[int(up[edge])].append(int(edge))
    result=np.zeros((len(head),len(net['outlets'])))
    for j,outlet in enumerate(net['outlets']):result[int(outlet),j]=1
    is_out=np.zeros(len(head),bool);is_out[net['outlets']]=True
    for node in np.argsort(head):
        if is_out[node] or not outgoing[int(node)]:continue
        edges=outgoing[int(node)];weight=q[edges]/np.sum(q[edges])
        result[int(node)]=np.sum(weight[:,None]*result[down[edges]],axis=0)
    return result


def adjacency(net):
    adj=[[] for _ in range(len(net['xyz']))]
    for e,(u,v) in enumerate(net['pair']):adj[int(u)].append((int(v),e));adj[int(v)].append((int(u),e))
    return adj


def route_path(net,adj,source,targets,radius,old_tree,prior_factor,turn_weight):
    xyz=net['xyz'];targets=set(map(int,targets));scale=float(np.median(net['r0']))
    heap=[(0.,int(source),-1)];dist={(int(source),-1):0.};parent={};last=None
    while heap:
        score,node,previous=heapq.heappop(heap);state=(node,previous)
        if score>dist.get(state,np.inf)+1e-12:continue
        if node in targets:last=state;break
        for nxt,edge in adj[node]:
            if nxt==previous:continue
            vec=xyz[nxt]-xyz[node];length=net['chord'][edge];turn=0.
            if previous>=0:
                incoming=xyz[node]-xyz[previous]
                cosine=np.dot(incoming,vec)/(np.linalg.norm(incoming)*length)
                turn=turn_weight*(1-np.clip(cosine,-1,1))
            travel=length*net['route_factor'][edge]/np.sqrt(max(radius[edge]/scale,1e-8))
            if old_tree is not None and old_tree[edge]:travel*=prior_factor
            if any(abs(xyz[node,a]-wall)<1e-9 and abs(xyz[nxt,a]-wall)<1e-9
                   for a,extent in enumerate(net['extent']) for wall in (0.,extent)):
                travel*=5
            new=score+travel+turn;key=(nxt,node)
            if new<dist.get(key,np.inf):dist[key]=new;parent[key]=(state,edge);heapq.heappush(heap,(new,nxt,node))
    if last is None:raise RuntimeError('The priority route did not connect the inlet to the outlet.')
    nodes=[last[0]];edges=[]
    while last in parent:last,edge=parent[last];nodes.append(last[0]);edges.append(edge)
    return nodes[::-1],edges[::-1]


def select_routes(net,adj,radius,assignment,old_tree,r):
    selected=np.zeros(len(net['pair']),bool);branches=[None]*len(net['inlets']);occupied=set()
    for j,outlet in enumerate(net['outlets']):
        trunk={int(outlet)}
        local=[[(v,e) for v,e in neighbors if v not in occupied] for neighbors in adj]
        for i in np.flatnonzero(assignment==j):
            nodes,edges=route_path(net,local,int(net['inlets'][i]),trunk,radius,old_tree,
                                   float(r['prior_factor']),float(r['turn_weight_m']))
            branches[int(i)]=(nodes,edges);selected[edges]=True;trunk.update(nodes)
        occupied.update(trunk)
    return selected,branches


def curved_lengths(net,branches):
    revised=net['chord'].copy()
    for branch in branches:
        if branch is None:continue
        nodes,edges=branch;points=net['xyz'][nodes]
        if len(points)<3:continue
        arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(points,axis=0),axis=1))]
        arc/=arc[-1]
        curve=[PchipInterpolator(arc,points[:,a]) for a in range(3)]
        for k,edge in enumerate(edges):
            samples=np.linspace(arc[k],arc[k+1],11)
            coords=np.column_stack([fn(samples) for fn in curve])
            revised[edge]=np.linalg.norm(np.diff(coords,axis=0),axis=1).sum()
    return revised


def extract(net,head,flow,shares,e):
    pair=net['pair'];u,v=pair.T;q=np.abs(flow)
    up=np.where(flow>=0,u,v);down=np.where(flow>=0,v,u)
    total=np.bincount(up,weights=q,minlength=len(net['xyz']))
    graph=nx.DiGraph();lam=float(e['length_weight_m_inv'])
    for edge in np.flatnonzero(q>1e-13):
        a,b=int(up[edge]),int(down[edge]);fraction=q[edge]/max(total[a],1e-30)
        graph.add_edge(a,b,index=int(edge),weight=float(-np.log(fraction)+lam*net['chord'][edge]))
    selected=set();routes=[]
    for i,inlet in enumerate(net['inlets']):
        for j,outlet in enumerate(net['outlets']):
            if shares[i,j]<float(e['minimum_outlet_share']):continue
            try:nodes=nx.shortest_path(graph,int(inlet),int(outlet),weight='weight')
            except nx.NetworkXNoPath:continue
            indices=[graph[a][b]['index'] for a,b in zip(nodes[:-1],nodes[1:])]
            selected.update(indices)
            routes.append(dict(inlet=i+1,outlet=j+1,share=float(shares[i,j]),edges=len(indices)))
    selected=np.asarray(sorted(selected),int)
    topology=nx.Graph();topology.add_edges_from(pair[selected])
    components=nx.number_connected_components(topology) if len(selected) else 0
    return selected,routes,dict(edges=len(selected),components=components,
        cycles=len(selected)-topology.number_of_nodes()+components if len(selected) else 0,
        max_degree=max(dict(topology.degree()).values()) if len(selected) else 0)


def run_one(c,seed,folder,progress=None):
    validate(c);folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    if progress:progress(f'Seed {seed}: Building the candidate graph')
    net=build_graph(c,seed);adj=adjacency(net);p=c['physics'];r=c['routing']
    if progress:progress(f'Seed {seed}: {len(net["xyz"])} nodes, {len(net["pair"])} candidate edges')
    if progress:progress(f'Seed {seed}: Solving the initial flow field')
    head,flow=flow_solve(net,np.pi*net['r0']**2,p)
    initial_shares=capture_shares(net,head,flow)[net['inlets']]
    assignment=np.argmax(initial_shares,axis=1)
    if progress:progress(f'Seed {seed}: Finding the initial priority routes')
    tree,branches=select_routes(net,adj,net['r0'],assignment,None,r)
    initial_tree=tree.copy();area=np.pi*net['r0']**2
    area[tree]*=float(r['initial_boost'])**2
    newlength=curved_lengths(net,branches);area*=net['length']/newlength;net['length']=newlength
    initial_volume=float(np.dot(area,net['length']));dissolved=0.;history=[]
    pending=None;pending_assignment=None;pending_count=0;updates=0
    steps=int(c['steps']);interval=int(r['update_interval'])
    step_started=time.perf_counter()
    if progress:progress(f'Seed {seed}: Starting dissolution updates, 0/{steps} steps')
    for step in range(steps+1):
        head,flow=flow_solve(net,area,p)
        volume=float(np.dot(area,net['length']))
        history.append((step,int(tree.sum()),volume,volume-initial_volume-dissolved))
        if step==steps:break
        release=dissolved_release(net,area,head,flow,p)
        delta=float(p['time_step_years'])*SECONDS_PER_YEAR*float(p['molar_volume_m3_mol'])*release
        area+=delta/net['length'];dissolved+=float(delta.sum())
        if (step+1)%interval==0:
            newhead,newflow=flow_solve(net,area,p)
            newshares=capture_shares(net,newhead,newflow)[net['inlets']]
            candidate_assignment=np.argmax(newshares,axis=1)
            candidate,newbranches=select_routes(net,adj,np.sqrt(area/np.pi),candidate_assignment,tree,r)
            changed=not np.array_equal(tree,candidate)
            if changed:
                same=(pending is not None and np.array_equal(pending,candidate)
                      and np.array_equal(pending_assignment,candidate_assignment))
                pending_count=pending_count+1 if same else 1
                pending=candidate.copy();pending_assignment=candidate_assignment.copy()
            else:pending=None;pending_assignment=None;pending_count=0
            if changed and pending_count>=2:
                newlength=curved_lengths(net,newbranches);area*=net['length']/newlength;net['length']=newlength
                tree,branches,assignment=candidate,newbranches,candidate_assignment
                pending=None;pending_assignment=None;pending_count=0;updates+=1
        if progress and ((step+1)%max(1,steps//20)==0 or step+1==steps):
            done=step+1
            elapsed=time.perf_counter()-step_started
            remaining=elapsed/done*(steps-done)
            estimate=(f', about {max(1,round(remaining/60))} min remaining at the current rate'
                      if done<steps else '')
            progress(f'Seed {seed}: {done}/{steps} steps{estimate}')
    shares=capture_shares(net,head,flow)[net['inlets']]
    selected,routes,topology=extract(net,head,flow,shares,c['extraction'])
    u,v=net['pair'].T
    outlet_flux=[float(np.sum(flow[v==o])-np.sum(flow[u==o])) for o in net['outlets']]
    summary=dict(software_version=SOFTWARE_VERSION,seed=int(seed),steps=steps,candidate_nodes=len(net['xyz']),candidate_edges=len(net['pair']),
      inlet_count=len(net['inlets']),outlet_count=len(net['outlets']),initial_assignment=np.argmax(initial_shares,axis=1).tolist(),
      final_assignment=np.argmax(shares,axis=1).tolist(),initial_shares=initial_shares.tolist(),final_shares=shares.tolist(),
      outlet_flux_m3_s=outlet_flux,total_recharge_m3_s=float(p['recharge_m3_s']),
      initial_tree_edges=int(initial_tree.sum()),final_tree_edges=int(tree.sum()),accepted_route_updates=updates,
      initial_volume_m3=initial_volume,final_volume_m3=volume,dissolved_volume_m3=dissolved,
      max_balance_error_m3=float(np.max(np.abs(np.asarray(history)[:,3]))),
      selected_network=topology,significant_routes=routes,
      geology_volume=(dict(path=str(net['geology_volume']['path']),
                           world_origin_m=(net['geology_volume']['world_origin'].tolist()
                                           if net['geology_volume']['world_origin'] is not None else None),
                           unit_codes=sorted(map(int, net['geology_volume']['present'])),
                           filtered_candidate_edges=net['geology_filtered_edges'])
                      if net['geology_volume'] is not None else None),
      selected_edge_unit_counts={str(int(code)):int(np.count_nonzero(net['edge_unit_code'][selected]==code))
                                 for code in np.unique(net['edge_unit_code'][selected])},
      note='Selected edges are flow-supported centerlines; model radii are effective micro-throat radii.')
    np.savez_compressed(folder/'network.npz',xyz=net['xyz'],edge_nodes=net['pair'],
      chord_length_m=net['chord'],curved_length_m=net['length'],initial_radius_m=net['r0'],
      final_radius_m=np.sqrt(area/np.pi),flow_m3_s=flow,head_m=head,
      inlet_nodes=net['inlets'],outlet_nodes=net['outlets'],selected_edges=selected,
      initial_tree_mask=initial_tree,final_tree_mask=tree,history=np.asarray(history),
      edge_unit_code=net['edge_unit_code'],node_unit_code=net['node_unit_code'],
      edge_hydraulic_factor=net['hydraulic_factor'],
      edge_dissolution_factor=net['dissolution_factor'],
      edge_route_cost_factor=net['route_factor'])
    (folder/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    (folder/'parameters.json').write_text(json.dumps(c,ensure_ascii=False,indent=2),encoding='utf-8')
    return summary


def run_project(c,output,progress=None):
    validate(c);output=Path(output);output.mkdir(parents=True,exist_ok=True)
    summaries=[]
    for i in range(int(c['realizations'])):
        seed=int(c['seed'])+i
        path=output/f'realization_{i+1:03d}'
        result=run_one(c,seed,path,progress)
        from visualization import export_visuals
        export_visuals(path,c)
        summaries.append(result)
        if progress:progress(f'Completed realization {i+1}/{c["realizations"]}: {path}')
    project=dict(software_version=SOFTWARE_VERSION,created=datetime.now().isoformat(timespec='seconds'),name=c['name'],
                 realizations=len(summaries),runs=[f'realization_{i+1:03d}' for i in range(len(summaries))])
    (output/'project.json').write_text(json.dumps(project,ensure_ascii=False,indent=2),encoding='utf-8')
    return summaries


if __name__=='__main__':
    parser=argparse.ArgumentParser(description='KarstWeave three-dimensional karst conduit centerline generator')
    parser.add_argument('--version',action='version',version=f'KarstWeave {SOFTWARE_VERSION}')
    parser.add_argument('--config',type=Path,default=Path(__file__).parent/'config'/'default.json')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--steps',type=int)
    args=parser.parse_args()
    config=json.loads(args.config.read_text(encoding='utf-8'))
    if args.steps is not None:config['steps']=args.steps
    run_project(config,args.output,print)
