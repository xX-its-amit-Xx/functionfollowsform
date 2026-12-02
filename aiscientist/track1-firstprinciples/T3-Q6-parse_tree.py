import json, sys

path = sys.argv[1]
tree = json.load(open(path, encoding='utf-8'))

TARGET = 'R-HSA-5357801'

def find(nodes, stId):
    for n in nodes:
        if n.get('stId') == stId:
            return n
        sub = n.get('children') or []
        r = find(sub, stId)
        if r:
            return r
    return None

node = find(tree, TARGET)
print('root:', node['stId'], node['name'], 'type', node.get('type'))

def walk(n, depth, out):
    out.append((depth, n.get('stId'), n.get('name'), n.get('type')))
    for c in (n.get('children') or []):
        walk(c, depth + 1, out)

out = []
walk(node, 0, out)
# print pathway-level nodes only to depth 3
for d, s, nm, t in out:
    if d <= 2:
        print('  ' * d, d, s, t, nm)
print('TOTAL NODES UNDER PCD:', len(out))
print('REACTION-LIKE LEAVES:', sum(1 for d, s, nm, t in out if t != 'Pathway'))
types = {}
for d, s, nm, t in out:
    types[t] = types.get(t, 0) + 1
print('types:', types)
