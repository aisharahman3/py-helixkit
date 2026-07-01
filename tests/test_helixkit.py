import helixkit as h
assert h.revcomp('ATGC')=='GCAT'
assert h.translate('ATGGCCTGA')=='MA'
assert h.find_orfs('AAATGAAATAA')[0][2]=='MK'
