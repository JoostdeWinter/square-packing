from find import *
from supplement import *
G=extended()
broad_geometry(G)
for i,g in thirds(G):
    proof=suggest(g,25)
    Path('new-part%d.json'%i).write_text(json.dumps(proof,separators=(',',':'))+'\n')
