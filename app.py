"""KarstWeave desktop interface."""
from __future__ import annotations

import copy
import importlib.util
import json
import sys
import queue
import tempfile
import threading
import webbrowser
from datetime import datetime
from pathlib import Path
import tkinter as tk
from tkinter import filedialog, messagebox, simpledialog, ttk

from PIL import Image, ImageTk

from engine import SOFTWARE_VERSION, run_project, validate
from geology_volume import load_volume

ROOT=Path(__file__).resolve().parent
DEFAULT=ROOT/'config'/'default.json'

FIELDS = {
    'Project and domain': [
        ('name', 'Project name', str),
        ('seed', 'Starting random seed', int),
        ('realizations', 'Number of realizations', int),
        ('steps', 'Dissolution updates', int),
        ('domain.extent_m', 'Domain size (x, y, z in m)', 'triple'),
        ('domain.spacing_m', 'Node spacing (m)', float),
        ('domain.max_nodes', 'Maximum node count', int),
        ('domain.jitter_fraction', 'Node jitter (fraction of spacing)', float),
        ('domain.max_edge_length_factor', 'Maximum candidate edge length (× spacing)', float),
    ],
    'Geological controls': [
        ('geology.volume.path', 'Lithology grid (.npz, optional)', str),
        ('geology.volume.use_analytic_guides', 'Use bedding and joint planes with the grid (Yes/No)', 'bool'),
        ('geology.heterogeneity_strength', 'Throat radius heterogeneity', float),
        ('geology.heterogeneity_smoothing_cells', 'Random field smoothing scale (cells)', float),
        ('geology.bedding.intercept_m', 'Bedding intercept z₀ (m)', float),
        ('geology.bedding.slope_x', 'Bedding slope along x', float),
        ('geology.bedding.slope_y', 'Bedding slope along y', float),
        ('geology.bedding.width_m', 'Bedding influence width (m)', float),
        ('geology.bedding.strength', 'Bedding influence strength', float),
        ('geology.joint.intercept_m', 'Joint intercept y₀ (m)', float),
        ('geology.joint.slope_x', 'Joint slope along x', float),
        ('geology.joint.slope_z', 'Joint slope along z', float),
        ('geology.joint.width_m', 'Joint influence width (m)', float),
        ('geology.joint.strength', 'Joint influence strength', float),
    ],
    'Flow and dissolution': [
        ('physics.recharge_m3_s', 'Total recharge (m³ s⁻¹)', float),
        ('physics.background_radius_m', 'Background throat radius (m)', float),
        ('physics.minimum_radius_m', 'Minimum initial radius (m)', float),
        ('physics.maximum_initial_radius_m', 'Maximum initial radius (m)', float),
        ('physics.reaction_rate_m_s', 'Reaction rate coefficient (m s⁻¹)', float),
        ('physics.molar_volume_m3_mol', 'Molar volume (m³ mol⁻¹)', float),
        ('physics.inlet_concentration_mol_m3', 'Inlet concentration (mol m⁻³)', float),
        ('physics.equilibrium_concentration_mol_m3', 'Equilibrium concentration (mol m⁻³)', float),
        ('physics.time_step_years', 'Model time per update (years)', float),
    ],
    'Routing and extraction': [
        ('routing.initial_boost', 'Initial preferred route radius multiplier', float),
        ('routing.update_interval', 'Route update interval (steps)', int),
        ('routing.prior_factor', 'Existing route cost multiplier', float),
        ('routing.turn_weight_m', 'Turn penalty (m)', float),
        ('extraction.minimum_outlet_share', 'Minimum outlet flow share τ', float),
        ('extraction.length_weight_m_inv', 'Route length weight λ (m⁻¹)', float),
    ],
}


def get_path(data,path):
    for key in path.split('.'):data=data[key]
    return data


def set_path(data,path,value):
    keys=path.split('.')
    for key in keys[:-1]:data=data[key]
    data[keys[-1]]=value


class ScrollFrame(ttk.Frame):
    def __init__(self,parent):
        super().__init__(parent)
        canvas=tk.Canvas(self,borderwidth=0,highlightthickness=0)
        bar=ttk.Scrollbar(self,orient='vertical',command=canvas.yview)
        self.body=ttk.Frame(canvas,padding=16)
        self.body.bind('<Configure>',lambda e:canvas.configure(scrollregion=canvas.bbox('all')))
        window=canvas.create_window((0,0),window=self.body,anchor='nw')
        canvas.bind('<Configure>',lambda e:canvas.itemconfigure(window,width=e.width))
        canvas.configure(yscrollcommand=bar.set)
        canvas.pack(side='left',fill='both',expand=True);bar.pack(side='right',fill='y')


class Studio(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title(f'KarstWeave {SOFTWARE_VERSION} | 3D Karst Conduit Centerline Generator')
        self.geometry('1100x760');self.minsize(900,620)
        self.config_data=json.loads(DEFAULT.read_text(encoding='utf-8'))
        self.vars={};self.field_types={};self.messages=queue.Queue();self.running=False
        self.latest=None;self.preview_image=None;self.preview_photo=None
        self._build()
        self._populate(self.config_data)
        self.after(150,self._drain)

    def _build(self):
        top=ttk.Frame(self,padding=(16,12));top.pack(fill='x')
        ttk.Label(top,text='KarstWeave · 3D Karst Conduit Centerline Generator',
                  font=('Segoe UI',17,'bold')).pack(anchor='w')
        ttk.Label(top,text='Candidate graph → Shared flow field → Dissolution → Outlet flow partitioning → Centerlines',
                  foreground='#476a80').pack(anchor='w',pady=(4,0))
        actions=ttk.Frame(self,padding=(16,0));actions.pack(fill='x')
        for label,cmd in [('Load configuration',self.load_config),('Save configuration',self.save_config),
                          ('Restore defaults',self.reset),('Validate configuration',self.check),('Generate',self.start)]:
            ttk.Button(actions,text=label,command=cmd).pack(side='left',padx=(0,9))
        self.progress=ttk.Progressbar(actions,mode='indeterminate',length=160)
        self.progress.pack(side='right')
        self.status_label=ttk.Label(self,text='Ready',anchor='e',justify='right',padding=(16,4))
        self.status_label.pack(fill='x')
        self.status_label.bind('<Configure>',lambda event:self.status_label.configure(wraplength=event.width-32))
        self.tabs=ttk.Notebook(self);self.tabs.pack(fill='both',expand=True,padx=16,pady=10)
        for title,items in FIELDS.items():
            frame=ScrollFrame(self.tabs);self.tabs.add(frame,text=title)
            for row,(key,label,kind) in enumerate(items):
                ttk.Label(frame.body,text=label).grid(row=row,column=0,sticky='w',padx=(0,12),pady=7)
                var=tk.StringVar();entry=ttk.Entry(frame.body,textvariable=var,width=30)
                entry.grid(row=row,column=1,sticky='ew',pady=7)
                self.vars[key]=var;self.field_types[key]=kind
                if key=='geology.volume.path':
                    ttk.Button(frame.body,text='Browse…',command=self.browse_volume).grid(
                        row=row,column=2,sticky='w',padx=(8,0))
                    ttk.Button(frame.body,text='Convert VTK…',command=self.convert_vtk).grid(
                        row=row,column=3,sticky='w',padx=(8,0))
            frame.body.columnconfigure(1,weight=1)
            if title=='Project and domain':
                r=len(items)
                ttk.Label(frame.body,text='Inlet coordinates (one x, y, z grid point per line)').grid(
                    row=r,column=0,columnspan=2,sticky='w',pady=(15,3))
                self.inlets=tk.Text(frame.body,height=5,width=42);self.inlets.grid(row=r+1,column=0,columnspan=2,sticky='ew')
                ttk.Label(frame.body,text='Outlet coordinates (one x, y, z grid point per line)').grid(
                    row=r+2,column=0,columnspan=2,sticky='w',pady=(15,3))
                self.outlets=tk.Text(frame.body,height=4,width=42);self.outlets.grid(row=r+3,column=0,columnspan=2,sticky='ew')
            if title=='Geological controls':
                row=len(items)
                ttk.Label(frame.body,text='Lithology unit rules (JSON). Include every unit code in the grid.').grid(
                    row=row,column=0,columnspan=4,sticky='w',pady=(16,3))
                self.unit_rules=tk.Text(frame.body,height=13,width=88,font=('Consolas',10))
                self.unit_rules.grid(row=row+1,column=0,columnspan=4,sticky='ew')
                ttk.Label(frame.body,
                    text='Non-karstifiable units block candidate edges. Karstifiable units set multipliers for hydraulic '
                         'conductance, dissolution, initial radius and route cost. Leave the grid field blank to use '
                         'the analytic bedding and joint planes alone.',
                    foreground='#476a80',wraplength=800).grid(
                    row=row+2,column=0,columnspan=4,sticky='w',pady=15)
        result=ttk.Frame(self.tabs,padding=14);self.tabs.add(result,text='Results')
        bar=ttk.Frame(result);bar.pack(fill='x')
        ttk.Button(bar,text='Open interactive 3D view',command=self.open_html).pack(side='left',padx=(0,8))
        ttk.Button(bar,text='Open run folder',command=self.open_folder).pack(side='left')
        ttk.Label(bar,text='Realization').pack(side='left',padx=(18,3))
        self.run_choice=ttk.Combobox(bar,state='readonly',width=29)
        self.run_choice.pack(side='left')
        self.run_choice.bind('<<ComboboxSelected>>',lambda _event:self.show_preview())
        self.result_label=ttk.Label(bar,text='No runs yet');self.result_label.pack(side='right')
        paned=ttk.Panedwindow(result,orient='horizontal');paned.pack(fill='both',expand=True,pady=10)
        left=ttk.Frame(paned);right=ttk.Frame(paned,width=540)
        right.pack_propagate(False)
        paned.add(left,weight=2);paned.add(right,weight=3)
        self.log=tk.Text(left,wrap='word',width=40,height=22,state='disabled',font=('Consolas',10))
        self.log.pack(fill='both',expand=True)
        self.preview=ttk.Label(right,text='3D preview appears here after the run.',anchor='center')
        self.preview.pack(fill='both',expand=True)
        self.preview.bind('<Configure>',self._fit_preview)
        ttk.Label(self,text='Outputs include parameters.json, summary.json, network.npz, centerline_edges.csv, '
                            'network_3d.png and offline interactive_3d.html.',
                  foreground='#5f7281',padding=(16,0)).pack(fill='x',pady=(0,10))

    def _populate(self,data):
        data=copy.deepcopy(data)
        default_volume=json.loads(DEFAULT.read_text(encoding='utf-8'))['geology']['volume']
        data['geology'].setdefault('volume',copy.deepcopy(default_volume))
        for key,value in default_volume.items():data['geology']['volume'].setdefault(key,copy.deepcopy(value))
        self.config_data=copy.deepcopy(data)
        for key,var in self.vars.items():
            value=get_path(data,key)
            var.set(', '.join(map(str,value)) if isinstance(value,list) else
                    ('Yes' if value else 'No') if isinstance(value,bool) else str(value))
        self.unit_rules.delete('1.0','end')
        self.unit_rules.insert('1.0',json.dumps(data['geology']['volume']['units'],ensure_ascii=False,indent=2))
        for widget,key in ((self.inlets,'inlets_m'),(self.outlets,'outlets_m')):
            widget.delete('1.0','end')
            widget.insert('1.0','\n'.join(', '.join(map(str,pt)) for pt in data[key]))

    def _collect(self):
        data=copy.deepcopy(self.config_data)
        for key,var in self.vars.items():
            kind=self.field_types[key];raw=var.get().strip()
            if kind=='bool' and raw.lower() not in ('true','false','1','0','yes','no','y','n'):
                raise ValueError('Enter Yes or No for the bedding and joint plane setting.')
            try:
                value=([float(x.strip()) for x in raw.split(',')] if kind=='triple'
                       else raw.lower() in ('true','1','yes','y') if kind=='bool'
                       else kind(raw))
            except Exception as exc:raise ValueError(f'Enter a valid value for {key}. Received {raw!r}.') from exc
            if kind=='triple' and len(value)!=3:raise ValueError('Enter three numbers for domain size (x, y, z).')
            set_path(data,key,value)
        try:data['geology']['volume']['units']=json.loads(self.unit_rules.get('1.0','end'))
        except Exception as exc:raise ValueError('Lithology unit rules must be valid JSON.') from exc
        for widget,key,label in ((self.inlets,'inlets_m','inlet'),(self.outlets,'outlets_m','outlet')):
            rows=[line.strip() for line in widget.get('1.0','end').splitlines() if line.strip()]
            try:data[key]=[[float(v.strip()) for v in row.split(',')] for row in rows]
            except Exception as exc:raise ValueError(f'Enter one x, y, z point per line for {label} coordinates.') from exc
        validate(data)
        return data

    def _append(self,message):
        self.log.configure(state='normal');self.log.insert('end',message+'\n')
        self.log.see('end');self.log.configure(state='disabled')

    def reset(self):self._populate(json.loads(DEFAULT.read_text(encoding='utf-8')))

    def browse_volume(self):
        name=filedialog.askopenfilename(title='Select a lithology grid',filetypes=[('Lithology grid','*.npz')])
        if name:
            path=Path(name).resolve()
            try:self.vars['geology.volume.path'].set(str(path.relative_to(ROOT)))
            except ValueError:self.vars['geology.volume.path'].set(str(path))

    def convert_vtk(self):
        if importlib.util.find_spec('vtk') is None:
            messagebox.showerror('VTK is required', 'Run this command in the KarstWeave Python environment.\n'
                                 'python -m pip install -r requirements-vtk.txt', parent=self)
            return
        filename=filedialog.askopenfilename(title='Select a closed VTK geological body',
            filetypes=[('VTK geological body','*.vtk *.vtu *.vti *.vtr *.vts *.vtp')])
        if not filename:return
        origin=simpledialog.askstring('World origin',
            'Enter the domain origin (x, y, z in metres) in the coordinate system of the VTK file.',
            parent=self,initialvalue='0,0,0')
        if origin is None:return
        code=simpledialog.askinteger('Lithology unit code','Assign a positive integer code to this geological body. '
                                      'The grid uses 0 for background.',parent=self,
                                      initialvalue=1,minvalue=1)
        if code is None:return
        try:
            from convert_geology_vtk import convert
            extent=[float(x.strip()) for x in self.vars['domain.extent_m'].get().split(',')]
            spacing=float(self.vars['domain.spacing_m'].get())
            world=[float(x.strip()) for x in origin.split(',')]
            if len(world)!=3 or len(extent)!=3:raise ValueError('Enter three numbers each for the origin and domain size.')
            output=ROOT/'data'/f'imported_geology_{datetime.now().strftime("%Y%m%d_%H%M%S")}.npz'
            result=convert(extent,[spacing]*3,world,[(code,filename)],[],output)
            self.vars['geology.volume.path'].set(str(output.relative_to(ROOT)))
            rules=json.loads(self.unit_rules.get('1.0','end'))
            rules.setdefault(str(code),dict(name=f'Imported unit {code}',karstifiable=True,
                hydraulic_factor=1.0,dissolution_factor=1.0,
                initial_radius_factor=1.0,route_cost_factor=1.0))
            self.unit_rules.delete('1.0','end')
            self.unit_rules.insert('1.0',json.dumps(rules,ensure_ascii=False,indent=2))
            messagebox.showinfo('Conversion complete',f'Created {output.name}.\n'
                f'Grid shape {result["shape"]}. Cell counts by unit {result["unit_counts"]}.\n'
                'Review the lithology unit rules, then select Validate configuration.')
        except Exception as exc:messagebox.showerror('Conversion failed',str(exc))

    def load_config(self):
        path=filedialog.askopenfilename(title='Load configuration',filetypes=[('JSON configuration','*.json')])
        if path:
            try:data=json.loads(Path(path).read_text(encoding='utf-8'));validate(data);self._populate(data)
            except Exception as exc:messagebox.showerror('Could not load configuration',str(exc))

    def save_config(self):
        try:data=self._collect()
        except Exception as exc:messagebox.showerror('Invalid configuration',str(exc));return
        path=filedialog.asksaveasfilename(title='Save configuration',defaultextension='.json',
                                          filetypes=[('JSON configuration','*.json')])
        if path:Path(path).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')

    def check(self):
        try:
            data=self._collect();n=[round(v/data['domain']['spacing_m'])+1 for v in data['domain']['extent_m']]
            volume=load_volume(data['geology']['volume'],data['domain']['extent_m'])
            note=(f'\nLithology grid {volume["codes"].shape} with unit codes {sorted(volume["present"])}.'
                  if volume is not None else '\nNo lithology grid selected.')
            messagebox.showinfo('Configuration is valid',
                f'Inlets {len(data["inlets_m"])} · Outlets {len(data["outlets_m"])}\n'
                f'Expected candidate nodes {n[0]*n[1]*n[2]:,}.'+note)
        except Exception as exc:messagebox.showerror('Invalid configuration',str(exc))

    def start(self):
        if self.running:return
        try:data=self._collect()
        except Exception as exc:messagebox.showerror('Invalid configuration',str(exc));return
        stamp=datetime.now().strftime('%Y%m%d_%H%M%S')
        runs=ROOT/'runs'
        folder=runs/f'run_{stamp}'
        try:
            runs.mkdir(exist_ok=True)
            try:
                folder.mkdir()
            except FileExistsError:
                folder=Path(tempfile.mkdtemp(prefix=f'run_{stamp}_',dir=runs))
        except OSError as exc:
            messagebox.showerror('Could not create run folder',str(exc),parent=self)
            return
        self.latest=folder;self.running=True;self.progress.start(12)
        self.status_label.configure(text='Starting calculation')
        self.result_label.configure(text=f'Running {folder.name}')
        self.tabs.select(self.tabs.tabs()[-1]);self._append(f'Started {folder}')
        def worker():
            try:
                results=run_project(data,folder,lambda msg:self.messages.put(('log',msg)))
                self.messages.put(('done',folder,results))
            except Exception as exc:self.messages.put(('error',str(exc)))
        threading.Thread(target=worker,daemon=True).start()

    def _drain(self):
        try:
            while True:
                item=self.messages.get_nowait();kind=item[0]
                if kind=='log':
                    self._append(item[1]);self.status_label.configure(text=item[1])
                elif kind=='error':
                    self.running=False;self.progress.stop();self.result_label.configure(text='Generation failed')
                    self.status_label.configure(text='Generation failed')
                    self._append('Generation failed. '+item[1]);messagebox.showerror('Generation failed',item[1])
                elif kind=='done':
                    self.running=False;self.progress.stop();folder,results=item[1],item[2]
                    status=f'Realizations complete ({len(results)})'
                    self.result_label.configure(text=status)
                    self.status_label.configure(text=status)
                    self._append(f'Finished {folder}')
                    self.run_choice['values']=[f'Realization {i+1:03d} · Seed {r["seed"]}' for i,r in enumerate(results)]
                    self.run_choice.current(0)
                    self.show_preview()
        except queue.Empty:pass
        self.after(150,self._drain)

    def open_html(self):
        if self.latest is None:messagebox.showinfo('No results','Generate a realization first.');return
        path=self._selected_folder()/'interactive_3d.html'
        if path.exists():webbrowser.open(path.resolve().as_uri())
        else:messagebox.showinfo('No results','The run is still in progress.')

    def _selected_folder(self):
        index=max(self.run_choice.current(),0)
        return self.latest/f'realization_{index+1:03d}'

    def show_preview(self):
        if self.latest is None:return
        png=self._selected_folder()/'network_3d.png'
        if png.exists():
            with Image.open(png) as image:
                self.preview_image=image.copy()
            self._fit_preview()

    def _fit_preview(self,_event=None):
        width=min(self.preview.winfo_width()-2,580)
        height=min(self.preview.winfo_height()-2,470)
        if self.preview_image is None or min(width,height)<1:
            return
        image=self.preview_image.copy()
        image.thumbnail((width,height))
        self.preview_photo=ImageTk.PhotoImage(image)
        self.preview.configure(image=self.preview_photo,text='')

    def open_folder(self):
        if self.latest and self.latest.exists():
            import os
            os.startfile(self.latest)
        else:messagebox.showinfo('No results','Generate a realization first.')


if __name__=='__main__':
    app=Studio()
    if '--self-test' in sys.argv:
        app.update()
        app._collect()
        app.destroy()
        print('STARTUP_OK')
    else:
        app.mainloop()
