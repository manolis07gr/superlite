# D22UCo: the uniform Ibn twin (D22UG setup) with cobalt

As D22SCo for the uniform composition: the Fe-group column split into Fe
(55%) and Co (45%), Co II-IV NLTE atoms (see ../D22SCo/README.md).

## D22UTCN: Ti, Cr and Ni added

D22UCo with the Fe-group column split as in he4p0's mass averages
(Dessart et al. 2021, Table A.7): of the Fe-group mass F, Ti 8.3e-4 F,
Cr 3.9e-3 F, Co 0.48 F (56Co and 59Co), Ni 0.128 F (58Ni), Fe the rest.
The model atoms add Ti II-III, Cr II-III and Ni II-IV (CMFGEN data, line cut
by f_to_s as for Co). The warm start is D22UCo's state with the new elements
in their ground states (`Tools/nltex_state_add_element.py`, which now inserts
an element at its place in Z). Aim: the UV blanketing of Ti, Cr and Ni that
D22UCo misses (its 1000-3500 A is 3-4 times CMFGEN's).
