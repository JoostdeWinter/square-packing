"""Audit the recorded axiom names for a finite proof. This reads receipts only."""
import re

def native_report(text,k):
    head=f"'SqCover.Block{k}.verified' depends on axioms: ["
    if text.count(head)!=1 or 'Build completed successfully' not in text or 'sorryAx' in text:
        raise ValueError('incomplete assembly receipt')
    axioms=text.split(head,1)[1].split(']',1)[0].split(',')
    listed=[s.strip() for s in axioms]
    base={'propext','Quot.sound','Classical.choice'}
    tests={f'c_{i}_{j}' for i in range(12) for j in range(12)}|{name+str(k) for name in ['K','tab','lin','mass']}
    want=base|{x+'._native.native_decide.ax_1_1' for x in tests}
    if set(listed)!=want or len(listed)!=len(want):
        raise ValueError('unexpected axiom list '+str((set(listed)^want))[:300])
    print(f'k={k} assembly lists the three standard axioms and exactly {len(tests)} native tests.')
