I’ve attached a supplement for the last 11 assignments in the W1 certificate work. It starts from the assigned marks and reconstructs the geometric bounds without importing saved enclosures. To replay just these 11, extract the ZIP and run `python3 -IB verify.py --jobs 4` with Python 3.10+ and GNU C++17 with OpenMP.

Six assignments close by paths and geometric exclusions. The four grid cases use 289 integer combinations checked against regenerated inequalities. For 6431 the checker verifies the numerical premises of the corner argument in both coordinate frames.

Together with the earlier certificates, this covers all 8,400 listed assignments. These are author-side checks. The grid and corner arguments reuse the submitted work, and the supplement does not independently establish completeness of the assignment list. I hope the smaller examples and explicit branch instructions help with review.
