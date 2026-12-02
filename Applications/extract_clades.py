#!/usr/bin/env python3
"""
Extract per-sample clade presence/absence, clade MRCA heights and tree length from BEAST
.trees files, for later ESS analysis in R.

Why Python: the work is one pass per internal node per tree (13503 trees x ~1000 nodes =
1.3e7 iterations per file). That is a few minutes here and ~35 minutes as an R-level loop.

Clade identity is the thing that must be right. Tips are mapped through each file's own
Translate block onto ONE reference labelling (the first method processed for the dataset),
and a clade is keyed by the resulting bitmask. All methods of a dataset are processed in a
single run so the keys are directly comparable -- doing this per file, with ids assigned in
order of first appearance, silently compares unrelated clades.

Writes, per dataset, one gzipped matrix per method with IDENTICAL columns:
  <ds>_<method>_presence.tsv.gz   samples x clades, 0/1
  <ds>_<method>_heights.tsv.gz    samples x clades, height or NA
  <ds>_<method>_treelength.tsv    one value per sample
"""
import sys, os, gzip, re, argparse
from array import array
from collections import Counter


def read_translate(path):
    """number -> taxon label, from the NEXUS Translate block."""
    tr = {}
    with open(path) as fh:
        in_block = False
        for line in fh:
            s = line.strip()
            if s.lower().startswith('translate'):
                in_block = True
                continue
            if in_block:
                if s.startswith('tree ') or s == ';':
                    break
                m = re.match(r'^(\d+)\s+(.+?),?$', s)
                if m:
                    tr[int(m.group(1))] = m.group(2).rstrip(',')
    if not tr:
        raise SystemExit('no Translate block in ' + path)
    return tr


def parse_tree(nwk, idxmap):
    """
    One Newick string -> (list of (mask, height) for internal clades, tree length).

    Built bottom-up because Newick puts a node's branch length after its subtree, then a
    top-down pass assigns root-to-node distances. Height is time before the most recent
    tip, matching BEAST.
    """
    node_mask, node_kids = [], []
    stack, kids = [], []
    total_len = 0.0
    i, n = 0, len(nwk)

    def brlen(i):
        if i < n and nwk[i] == ':':
            j = i + 1
            while j < n and nwk[j] not in '(),;':
                j += 1
            return float(nwk[i + 1:j]), j
        return 0.0, i

    while i < n:
        c = nwk[i]
        if c == '(':
            stack.append(kids); kids = []; i += 1
        elif c == ')':
            mask = 0
            for cid, _ in kids:
                mask |= node_mask[cid]
            node_mask.append(mask); node_kids.append(kids)
            nid = len(node_mask) - 1
            kids = stack.pop()
            i += 1
            bl, i = brlen(i)
            total_len += bl
            kids.append((nid, bl))
        elif c == ',':
            i += 1
        elif c.isdigit():
            j = i
            while j < n and nwk[j].isdigit():
                j += 1
            tip = int(nwk[i:j]); i = j
            node_mask.append(1 << idxmap[tip]); node_kids.append([])
            nid = len(node_mask) - 1
            bl, i = brlen(i)
            total_len += bl
            kids.append((nid, bl))
        else:
            i += 1

    root = kids[-1][0]
    depth = [0.0] * len(node_mask)
    stack2 = [root]
    max_tip = 0.0
    while stack2:
        v = stack2.pop()
        if not node_kids[v]:
            if depth[v] > max_tip:
                max_tip = depth[v]
            continue
        for cid, bl in node_kids[v]:
            depth[cid] = depth[v] + bl
            stack2.append(cid)

    out = []
    for v in range(len(node_mask)):
        if node_kids[v]:
            out.append((node_mask[v], max_tip - depth[v]))
    return out, total_len


def scan(path, ref_labels, key_id, ntax):
    """Returns per-sample clade-id arrays, height arrays, and tree lengths."""
    tr = read_translate(path)
    lab2idx = {lab: i for i, lab in enumerate(ref_labels)}
    missing = [l for l in tr.values() if l not in lab2idx]
    if missing:
        raise SystemExit(f'{os.path.basename(path)}: {len(missing)} labels not in reference set')
    idxmap = {num: lab2idx[lab] for num, lab in tr.items()}
    full = (1 << ntax) - 1

    ids_per_tree, hts_per_tree, tlen = [], [], array('d')
    with open(path) as fh:
        for line in fh:
            if not line.lstrip().startswith('tree '):
                continue
            p = line.find('(')
            clades, tl = parse_tree(line[p:].rstrip().rstrip(';'), idxmap)
            ids, hts = array('i'), array('d')
            for mask, h in clades:
                if mask == full:
                    continue                      # root clade, in every tree
                v = key_id.get(mask)
                if v is None:
                    v = len(key_id); key_id[mask] = v
                ids.append(v); hts.append(h)
            ids_per_tree.append(ids); hts_per_tree.append(hts); tlen.append(tl)
            if len(tlen) % 2000 == 0:
                print(f'    {len(tlen)} trees', file=sys.stderr, flush=True)
    return ids_per_tree, hts_per_tree, tlen


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default='trees_long')
    ap.add_argument('--out', default='clade_series')
    ap.add_argument('--dataset', required=True)
    ap.add_argument('--methods', default='Default,Targeted')
    ap.add_argument('--min-trees', type=int, default=1000,
                    help='skip a method whose file has fewer trees than this (still sparse)')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    files = {}
    for m in a.methods.split(','):
        hits = [f for f in os.listdir(a.dir)
                if f.startswith(f'{a.dataset}_{m}_') and f.endswith('_combined.trees')]
        if not hits:
            print(f'  {m}: no file', file=sys.stderr); continue
        p = os.path.join(a.dir, hits[0])
        n = sum(1 for l in open(p) if l.lstrip().startswith('tree '))
        if n < a.min_trees:
            print(f'  {m}: only {n} trees, skipping (still sparse)', file=sys.stderr); continue
        files[m] = p
    if len(files) < 2:
        raise SystemExit('need at least two methods with dense files')

    first = next(iter(files.values()))
    tr = read_translate(first)
    ref_labels = [tr[k] for k in sorted(tr)]
    ntax = len(ref_labels)
    print(f'{a.dataset}: {ntax} taxa, methods {list(files)}', file=sys.stderr)

    key_id = {}                      # clade bitmask -> column id, SHARED across methods
    res = {}
    for m, p in files.items():
        print(f'  {m}', file=sys.stderr)
        res[m] = scan(p, ref_labels, key_id, ntax)

    nkey = len(key_id)
    counts = {m: Counter() for m in res}
    for m, (ids, _, _) in res.items():
        for arr in ids:
            counts[m].update(arr)
    ns = {m: len(res[m][2]) for m in res}

    # columns: clades that vary in at least one method (presence) / are common (heights)
    pres_cols = sorted({k for m in res for k in counts[m]
                        if 0.05 < counts[m][k] / ns[m] < 0.95})
    hgt_cols = sorted({k for m in res for k in counts[m]
                       if counts[m][k] / ns[m] >= 0.5})
    id2mask = {v: k for k, v in key_id.items()}
    def keyname(cid):
        return format(id2mask[cid], 'x')          # hex bitmask: stable across files
    print(f'  {nkey} distinct clades | {len(pres_cols)} variable | {len(hgt_cols)} common',
          file=sys.stderr)

    for m, (ids, hts, tlen) in res.items():
        pos_p = {c: j for j, c in enumerate(pres_cols)}
        pos_h = {c: j for j, c in enumerate(hgt_cols)}
        base = os.path.join(a.out, f'{a.dataset}_{m}')
        with gzip.open(base + '_presence.tsv.gz', 'wt') as out:
            out.write('\t'.join(keyname(c) for c in pres_cols) + '\n')
            for arr in ids:
                row = ['0'] * len(pres_cols)
                for cid in arr:
                    j = pos_p.get(cid)
                    if j is not None:
                        row[j] = '1'
                out.write('\t'.join(row) + '\n')
        with gzip.open(base + '_heights.tsv.gz', 'wt') as out:
            out.write('\t'.join(keyname(c) for c in hgt_cols) + '\n')
            for arr, harr in zip(ids, hts):
                row = ['NA'] * len(hgt_cols)
                for cid, h in zip(arr, harr):
                    j = pos_h.get(cid)
                    if j is not None:
                        row[j] = f'{h:.6g}'
                out.write('\t'.join(row) + '\n')
        with open(base + '_treelength.tsv', 'w') as out:
            out.write('treeLength\n')
            for v in tlen:
                out.write(f'{v:.6f}\n')
        print(f'  wrote {m}: {ns[m]} samples', file=sys.stderr)


if __name__ == '__main__':
    main()
