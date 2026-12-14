"""Small negative controls. All corruptions are in memory or a temporary directory."""
from quick import *
from copy import deepcopy
from tempfile import TemporaryDirectory
from reproduce import tree,signature
import os

def reject(test,label):
    try:test()
    except (ValueError,AssertionError,TypeError):
        print('Rejected',label)
        return
    raise AssertionError('accepted '+label)

def tests():
    book=load(root/'results/decisions.json')
    events=[e for group in book.values()for e in group]
    folder=root/'enclosures'
    first=next(e for e in events if e[0]=='path'and len(e[3])==2)
    pose=read(folder/first[2])
    assert proof(pose,certificate=first[3])
    bad=deepcopy(first[3])
    bad[1][0]=bad[0][0]
    reject(lambda:proof(pose,certificate=bad),'two path tests on the same axis')
    bad=deepcopy(first[3])
    bad[0][3][0]=bad[0][4][0]
    reject(lambda:proof(pose,certificate=bad),'repeated tile in a path')
    bad=deepcopy(book)
    bad.pop(next(iter(bad)))
    reject(lambda:verify(bad,folder),'missing branch')
    e=next(e for e in events if e[0]=='grid')
    _,name,h,_,_=e
    v,data=profile(None,folder/h,False,check_paths=True)
    table=load(cert/(name+'.json'))
    i=min(map(int,table))
    sel=list(selections(v))[i]
    w=table[str(i)]
    def test(w):check_one(system(sel,v,data,w),w,7*len(sel))
    test(w)
    wrong=deepcopy(w);wrong[0][1]=0
    reject(lambda:test(wrong),'zero multiplier')
    wrong=deepcopy(w);wrong[-1][0]=10**8
    reject(lambda:test(wrong),'nonexistent row')
    with TemporaryDirectory()as d:
        p=Path(d)/'state'
        p.write_bytes(b'abc')
        stamp=p.stat()
        old=tree(Path(d))
        p.write_bytes(b'abd')
        os.utime(p,ns=(stamp.st_atime_ns,stamp.st_mtime_ns))
        new=tree(Path(d))
        assert old!=new
        assert signature('final',old,'test')!=signature('final',new,'test')
        print('PASS same-size same-mtime change invalidates checkpoint and downstream key')
    print('PASS negative controls')
if __name__=='__main__':tests()

