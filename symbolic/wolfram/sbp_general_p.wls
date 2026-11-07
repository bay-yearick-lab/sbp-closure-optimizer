#!/usr/bin/env wolframscript


p = 3
r = 2*p

Array[l, r * (r + 1) / 2]
Array[q, r * (r - 1) / 2]
Array[a, p]
Array[ZeroIndices, p]

n = 0
L = Table[If[j<=i, n=n+1;l[n], 0.0], {i, 1, r}, {j, 1, r}]
H = L . Transpose[L]

n = 0

If[p==2, a[1] = 2/3; a[2] = -1/12]
If[p==3, a[1] = 3/4; a[2] = -3/20; a[3] = 1/60]
If[p==4, a[1] = 4/5; a[2] = -1/5; a[3] = 4/105; a[4] = -1/280]

Q = Table[If[j>i && j<=r, n=n+1;q[n], If[j>r && i>p && (j-i)<=p, a[j-i], 0.0]], {i, 1, r}, {j, 1, r+p}]
Q[[1, 1]] = -1/2

Do[If[j<i, Q[[i, j]] = -Q[[j, i]]], {i, 1, r}, {j, 1, r}]

x = Range[r+p]

error[k_] := Q . x^k - k * H . x[[;;r]]^(k-1)

e = Table[0.0, {i, 1, r}, {j, 1, r}]

Do[e[[k+1, ;;]] = error[k], {k, 0, r-1}]

n = r * (r + 1) /2 - (r-1)

Do[l[n] = 0.0; ZeroIndices[i] = n; n = n - (r-i), {i, 1, p}]

eqns = {}
Do[AppendTo[eqns, e[[i, j]] == 0.0], {i, 1, r}, {j, 1, r}]

coeff = {}
Do[AppendTo[coeff, q[i]], {i, 1, r * (r - 1) / 2}]
Do[AppendTo[coeff, l[i]], {i, 1, r * (r + 1) / 2}]

coeff = DeleteCases[DeleteCases[coeff, _Rational], _Real]

coeff =  Extract[Solve[eqns, coeff], 1]
Print[coeff]

Do[q[i] = q[i] /. coeff[[i]], {i, r * (r - 1) / 2}]

lenq = r * (r - 1) / 2
lenh = r * (r + 1) / 2

Do[coeff = Delete[coeff, 1], {i, lenq}]

Do[coeff = Insert[coeff, abc, ZeroIndices[p-i+1]], {i, p}]

Do[If[coeff[[i]]=!=abc, l[i] = l[i] /. coeff[[i]]], {i, 1, lenh}]

(* Search for quadrature weights *)

n = 0
wQ = Table[If[j>i && j<=r && i<=r, n=n+1;q[n], If[j>r && p<i && (j-i)<=p && i=!=j, a[j-i], 0.0]], {i, 1, r+r}, {j, 1, r+r}]
wQ[[1, 1]] = -1/2

Do[If[j<i, wQ[[i, j]] = -wQ[[j, i]]], {i, 1, r+r}, {j, 1, r+r}]

wH = Table[If[i<=r && j<=r, H[[i, j]], If[i==j, 1.0, 0.0]], {i, 1, r+r}, {j, 1, r+r}]

D1 = Inverse[wH] . wQ

Array[w, r]

weightsMatrix = Table[If[i==j, If[i<=r, w[i] ,1.0], 0.0], {i, 1, r+r}, {j, 1, r+r}]

wD1 = weightsMatrix . D1

weightsList = {}
Do[AppendTo[weightsList, weightsMatrix[[i, i]]], {i, 1, r}]

eqns = {}
Do[AppendTo[eqns, Total[wD1[[All, i]]] == 0.0], {i, 1, r+p}]

weightsList = Extract[Solve[eqns, weightsList], 1]

Print[weightsList]
Do[w[i] = w[i] /. weightsList[[i]], {i, r}]

w = Table[w[i], {i, r}]

Print[w]

Export["sbp_general_Q.csv", Flatten[N[Q]], "CSV"]
Export["sbp_general_H.csv", Flatten[N[H]], "CSV"]
Export["sbp_general_w.csv", w, "CSV"]
