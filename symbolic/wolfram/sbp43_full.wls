#!/usr/bin/env wolframscript


a = 2.0/3.0
b = -1.0/12.0

Q = {{-1/2,  q01,  q02,  q03, 0, 0},
     {-q01,    0,  q12,  q13, 0, 0},
     {-q02, -q12,    0,  q23, b, 0},
     {-q03, -q13, -q23,    0, a, b}}

L = {{l00,   0,   0,   0},
     {l10, l11,   0,   0},
     {l20, l21, l22,   0},
     {l30, l31, l32, l33}}

H = L . Transpose[L]

Q8 = {{-1/2,   q01, q02,  q03,    0,    0,    0,    0},
      {-q01,     0, q12,  q13,    0,    0,    0,    0},
      {-q02,  -q12,   0,  q23,    b,    0,    0,    0},
      {-q03,  -q13,-q23,    0,    a,    b,    0,    0},
      {    0,    0,  -b,   -a,    0,    a,    b,    0},
      {    0,    0,   0,   -b,   -a,    0,    a,    b},
      {    0,    0,   0,    0,   -b,   -a,    0,    a},
      {    0,    0,   0,    0,    0,   -b,   -a,    0}}

H8 = {{H[[1,1]], H[[1,2]], H[[1,3]], H[[1,4]], 0, 0, 0, 0},
      {H[[2,1]], H[[2,2]], H[[2,3]], H[[2,4]], 0, 0, 0, 0},
      {H[[3,1]], H[[3,2]], H[[3,3]], H[[3,4]], 0, 0, 0, 0},
      {H[[4,1]], H[[4,2]], H[[4,3]], H[[4,4]], 0, 0, 0, 0},
      {       0,        0,        0,        0, 1, 0, 0, 0},
      {       0,        0,        0,        0, 0, 1, 0, 0},
      {       0,        0,        0,        0, 0, 0, 1, 0},
      {       0,        0,        0,        0, 0, 0, 0, 1}}

x = {1, 2, 3, 4, 5, 6}

k = 0.0
e0 = Q . x^k - k * H . x[[1;;4]]^(k-1)
k = 1.0
e1 = Q . x^k - k * H . x[[1;;4]]^(k-1)
k = 2.0
e2 = Q . x^k - k * H . x[[1;;4]]^(k-1)
k = 3.0
e3 = Q . x^k - k * H . x[[1;;4]]^(k-1)

eqn1  = Extract[e0, 1] == 0.0
eqn2  = Extract[e0, 2] == 0.0
eqn3  = Extract[e0, 3] == 0.0
eqn4  = Extract[e0, 4] == 0.0

eqn5  = Extract[e1, 1] == 0.0
eqn6  = Extract[e1, 2] == 0.0
eqn7  = Extract[e1, 3] == 0.0
eqn8  = Extract[e1, 4] == 0.0

eqn9  = Extract[e2, 1] == 0.0
eqn10 = Extract[e2, 2] == 0.0
eqn11 = Extract[e2, 3] == 0.0
eqn12 = Extract[e2, 4] == 0.0

eqn13 = Extract[e3, 1] == 0.0
eqn14 = Extract[e3, 2] == 0.0
eqn15 = Extract[e3, 3] == 0.0
eqn16 = Extract[e3, 4] == 0.0

eqns = {eqn1 , eqn2 , eqn3 , eqn4 , eqn5 , eqn6 , eqn7 , eqn8 , eqn9 , eqn10 ,
        eqn11, eqn12, eqn13, eqn14, eqn15, eqn16}

D1 = Inverse[H8] . Q8
W = DiagonalMatrix[{w0, w1, w2, w3, 1, 1, 1, 1}]

WD1 = W . D1

we = Total[WD1]

Do[AppendTo[eqns, If[i==1, we[[i]] == -1, we[[i]] == 0.0]], {i, 1, 6}]

l30 = 0.0
l20 = 0.0

{q01, q02, q03, q12, q13, q23,
 l00, l10, l11, l21, l22, l31, l32, l33,
 w0, w1, w2, w3} = Last @@@
Rationalize[Extract[Solve[eqns,
{q01, q02, q03, q12, q13, q23,
 l00, l10, l11, l21, l22, l31, l32, l33,
 w0, w1, w2, w3, w4}], 1]]

Qcoefficients = N[{Q[[1,1]], Q[[1,2]], Q[[1,3]], Q[[1,4]], Q[[1,5]], Q[[1,6]],
                   Q[[2,1]], Q[[2,2]], Q[[2,3]], Q[[2,4]], Q[[2,5]], Q[[2,6]],
                   Q[[3,1]], Q[[3,2]], Q[[3,3]], Q[[3,4]], Q[[3,5]], Q[[3,6]],
                   Q[[4,1]], Q[[4,2]], Q[[4,3]], Q[[4,4]], Q[[4,5]], Q[[4,6]]}]

Hcoefficients = FullSimplify[{H[[1,1]], H[[1,2]], H[[1,3]], H[[1,4]],
                              H[[2,1]], H[[2,2]], H[[2,3]], H[[2,4]],
                              H[[3,1]], H[[3,2]], H[[3,3]], H[[3,4]],
                              H[[4,1]], H[[4,2]], H[[4,3]], H[[4,4]]}]


Export["sbp43_full_Q.csv", Qcoefficients, "CSV"]
Export["sbp43_full_H.csv", Hcoefficients, "CSV"]
Export["sbp43_full_w.csv", Diagonal[N[W]], "CSV"]
