---
name: "sleep-analysis-automatic-tool"
description: "Summarize Sirenia-style (mouse)_(stim/sham)_bout.tsv sleep scoring exports into a Prism-ready xlsx (ALL-ALL and hourly epochs, minutes, %, count, length)."
---

# Sleep analysis automatic tool

Turns a folder of `<mouse>_<condition>_bout.tsv` files into one xlsx built for pasting straight into GraphPad Prism grouped tables.

## Input conventions
- File name: `<mouse>_<condition>_bout.tsv`. The ONLY separator is `_`. A `-` inside the mouse ID is part of the ID (e.g. `260910-1` is one mouse). Condition is matched case-insensitively (sham / stim).
- Ignore other files in the folder (e.g. `*_score_frequencies*.tsv`).
- Each bout.tsv has a 2-row header: row 1 = group (`ALL`, `Day 0`, `Day 1`, ...), row 2 = `ALL / Light / Dark`. Use ONLY the `ALL` sub-column of each group; ignore Light and Dark. Locate columns by header, never by fixed index (Light/Dark layout varies between files).
- "Day n" = one 1-hour block. There must be 6 hour blocks.

## Rules
1. Output is a single .xlsx.
2. Only the ALL sub-column of each group is used.
3. Hour blocks: if Day blocks beyond Day 0-5 exist, drop blocks whose `Duration (min)` deviates from 60 by more than 5 min (trailing partial blocks, a leading empty Day 0, etc.). The remaining blocks become Hour 1..6 in order. Example seen: a file whose Day 0 was empty and Day 1 was 0.17 min, so Day 2-7 became Hour 1-6. If not exactly 6 remain, report it to the user.
4. Sheet `ALL`: ALL-ALL column. One block per metric (Epochs, Minutes, %, Count, Length (s)); rows = state (Wake, Non REM, REM, Sleep); columns = Sham [mice...] then Stim [mice...], same mouse order in both groups (pairing).
5. Sheet `Hourly`: one block per metric x state; rows = Hour 1-6; same column layout.
6. Sheet `Info`: per file, which Day blocks were used/excluded and their durations, plus notes and missing files.
7. Length = mean bout length in seconds; leave blank when Count = 0 (undefined, not zero).
8. Other / Other Sleep are omitted (they only appear in the trailing partial-epoch block). If they are ever nonzero inside a kept hour block, tell the user.
9. A missing mouse x condition file stays as blank cells, and is listed in Info.

## Workflow
1. List the user's folder (device_list_dir) and stage all `*_bout.tsv` files (device_stage_files) into the container. If device_bash can mount the folder, it can be run there instead.
2. Save the script below to the scratchpad and run: `python3 build.py "<staged folder>" "<out>.xlsx"`. Default output name: `ZT0-6_bout_summary.xlsx` unless the user specifies one.
3. Verify: for each file, sum of hourly Minutes per state should match ALL-ALL within ~1 min (the difference is the trailing partial block). Print the Info log and check every file kept 6 hours.
4. Copy to /mnt/user-data/outputs and device_commit_files into the same folder as the source files.
5. Report briefly (in Korean, technical terms in English): files processed, any Day-block remapping, missing files, anything unusual. Offer: recomputing ALL as the sum of Hour 1-6 instead of the raw ALL-ALL (which includes the trailing partial block), or a mouse-as-row layout.

## Script (build.py)

```python
import csv, glob, os, sys
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment

SRC = sys.argv[1]; OUT = sys.argv[2]
TOL = 5.0  # min, |duration-60| tolerance for an hour block

def parse(path):
    rows = list(csv.reader(open(path), delimiter='\t'))
    top, sub = rows[0], rows[1]
    groups, cur = [], None
    for i, (a, b) in enumerate(zip(top, sub)):
        if a: cur = a
        if b == 'ALL' and cur: groups.append((cur, i))
    table = {}
    for r in rows[2:]:
        if not r or not r[0].strip(): break
        table[r[0]] = r
    return groups, table

STATES = ['Wake', 'Non REM', 'REM', 'Sleep']
METRICS = [('Epochs', '{s} (Epochs)'), ('Minutes', '{s} (Minutes)'), ('%', '{s} (%)'),
           ('Count', '{s} Count'), ('Length (s)', '{s} Length')]

def num(x):
    try:
        v = float(x)
        return None if v != v else v
    except Exception:
        return None

data, log = {}, []
for f in sorted(glob.glob(os.path.join(SRC, '*_bout.tsv'))):
    base = os.path.basename(f)[:-len('_bout.tsv')]
    parts = base.split('_')
    mouse, cond = parts[0], parts[1].lower()
    groups, t = parse(f)
    def col(idx):
        d = {}
        for mname, pat in METRICS:
            for s in STATES:
                key = pat.format(s=s)
                if key in t: d[(mname, s)] = num(t[key][idx])
        for s in STATES:
            if d.get(('Count', s)) == 0: d[('Length (s)', s)] = None
        return d
    allidx = [i for g, i in groups if g == 'ALL'][0]
    days = [(g, i) for g, i in groups if g.startswith('Day')]
    if len(days) > 6:
        kept = [(g, i) for g, i in days if abs(float(t['Duration (min)'][i]) - 60) <= TOL]
    else:
        kept = days
    keptnames = [g for g, _ in kept]
    dropped = [g for g, _ in days if g not in keptnames]
    data[(mouse, cond)] = {'ALL': col(allidx), 'hours': [col(i) for _, i in kept]}
    log.append([base, mouse, cond, len(kept), ', '.join(keptnames),
                ', '.join(t['Duration (min)'][i] for _, i in kept), ', '.join(dropped),
                t['Duration (min)'][allidx]])

mice = sorted({m for m, _ in data})
found = sorted({c for _, c in data})
conds = [c for c in ['sham', 'stim'] if c in found] + [c for c in found if c not in ('sham', 'stim')]
nh = max(len(v['hours']) for v in data.values())

wb = Workbook()
B = Font(bold=True)
FILL = {0: PatternFill('solid', fgColor='DDEBF7'), 1: PatternFill('solid', fgColor='FCE4D6')}
C = Alignment(horizontal='center')

def header(ws, r, label):
    ws.cell(r, 1, label).font = B
    c = 2
    for ci, cond in enumerate(conds):
        fill = FILL[ci % 2]
        ws.cell(r, c, cond.capitalize()).font = B
        ws.cell(r, c).fill = fill; ws.cell(r, c).alignment = C
        ws.merge_cells(start_row=r, start_column=c, end_row=r, end_column=c + len(mice) - 1)
        for k, m in enumerate(mice):
            cc = ws.cell(r + 1, c + k, m); cc.font = B; cc.fill = fill; cc.alignment = C
        c += len(mice)

def write_row(ws, r, label, getter):
    ws.cell(r, 1, label)
    c = 2
    for cond in conds:
        for m in mice:
            v = data.get((m, cond))
            if v is not None:
                val = getter(v)
                if val is not None: ws.cell(r, c, val)
            c += 1

ws = wb.active; ws.title = 'ALL'
r = 1
for mname, _ in METRICS:
    ws.cell(r, 1, f'ALL-ALL | {mname}').font = Font(bold=True, size=12); r += 1
    header(ws, r, 'State'); r += 2
    for s in STATES:
        write_row(ws, r, s, lambda v, s=s, mname=mname: v['ALL'].get((mname, s))); r += 1
    r += 2
ws.column_dimensions['A'].width = 14

ws2 = wb.create_sheet('Hourly')
r = 1
for mname, _ in METRICS:
    for s in STATES:
        ws2.cell(r, 1, f'{s} | {mname}').font = Font(bold=True, size=12); r += 1
        header(ws2, r, 'Hour'); r += 2
        for h in range(nh):
            write_row(ws2, r, h + 1, lambda v, h=h, s=s, mname=mname:
                      v['hours'][h].get((mname, s)) if h < len(v['hours']) else None)
            r += 1
        r += 2

wi = wb.create_sheet('Info')
wi.append(['File', 'Mouse', 'Condition', 'Hours kept', 'Day blocks used (Hour 1..n)',
           'Durations (min)', 'Excluded Day blocks', 'ALL-ALL duration (min)'])
for c in wi[1]: c.font = B
for l in log: wi.append(l)
wi.append([]); wi.append(['Notes'])
wi.append([f'Exclusion rule: when more than Day 0-5 exist, Day blocks with |Duration-60| > {TOL} min are dropped'])
wi.append(['Length = mean bout length (s). Left blank when Count = 0 (undefined, not 0)'])
wi.append(['Other and Other Sleep omitted (only present in the trailing partial-epoch block)'])
missing = [f'{m}_{c}' for m in mice for c in conds if (m, c) not in data]
wi.append(['Missing file(s): ' + (', '.join(missing) or 'none')])
wi.column_dimensions['A'].width = 24; wi.column_dimensions['E'].width = 40
wb.save(OUT)
for l in log: print(l)
print('missing:', missing)
```