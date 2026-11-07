#!/usr/bin/env wolframscript

DumpGet["sbp43_restricted.mx"]

(*
q04 = 0.0
q14 = -1.0
l41 = 1.0
xx = Flatten[sol[[1;;5]]]

Print[xx[[1;;7]]]
Print[xx[[8;;14]]]
Print[xx[[15;;21]]]
Print[xx[[22;;28]]]
Print[xx[[29;;35]]]
*)

xx = Flatten[sol[[1;;5]]]

Quiet[Remove["t*"]]
Module[{write},
    write = Experimental`OptimizeExpression[xx, "OptimizationSymbol" -> t] /.
    HoldPattern[Experimental`OptimizedExpression[Block[{tempVars__},
    CompoundExpression[defs: Set[_, _] ..., expr_]]]] :> Block[{
    Set = "        real(8) :: " <> ToString[#1] &}, List[defs, expr]];
{"    subroutine dirichlet_sbp (wall, bpt, lhs, rhs, a0, a1, a2)",
 "        implicit none",
 "        integer, parameter ::  lwall = -100",
 "        integer, parameter ::  rwall = 100",
 "        integer, intent(in) :: wall, bpt",
 "        real(8) :: a0, a1, a2",
 "        real(8), dimension(-4:6) :: lhs",
 "        real(8), dimension(-6:4) :: rhs",
Most@write, "",
 "        lhs = 0.0",
 "        rhs = 0.0", ""}
] // Flatten // Export["dirichlet_sbp43r.f90", #, "Table"] &

$stream = OpenAppend["dirichlet_sbp43r.f90"]

Quiet[Remove["t*"]]
Module[{out},
    out = Experimental`OptimizeExpression[xx, "OptimizationSymbol" -> t] /.
    HoldPattern[Experimental`OptimizedExpression[Block[{tempVars__},
    CompoundExpression[defs: Set[_, _] ..., expr_]]]] :> Block[{
    Set = "          " <> ToString[#1] <> " = " <> ToString[FortranForm[#2]] &}, List[defs, expr]];
{Most@out,
"","",
"          select case (wall)",
"          case (lwall)",
"              select case (bpt)",
"              case (1)",
"                  lhs(0)  = " <> ToString@FortranForm@N@Part[out[[-1]], 1],
"                  lhs(1)  = " <> ToString@FortranForm@N@Part[out[[-1]], 2],
"                  lhs(2)  = " <> ToString@FortranForm@N@Part[out[[-1]], 3],
"                  lhs(3)  = " <> ToString@FortranForm@N@Part[out[[-1]], 4],
"                  lhs(4)  = " <> ToString@FortranForm@N@Part[out[[-1]], 5],
"                  lhs(5)  = " <> ToString@FortranForm@N@Part[out[[-1]], 6],
"                  lhs(6)  = " <> ToString@FortranForm@N@Part[out[[-1]], 7],
"                  return",
"              case (2)",
"                  lhs(-1) = " <> ToString@FortranForm@N@Part[out[[-1]], 8],
"                  lhs(0)  = " <> ToString@FortranForm@N@Part[out[[-1]], 9],
"                  lhs(1)  = " <> ToString@FortranForm@N@Part[out[[-1]],10],
"                  lhs(2)  = " <> ToString@FortranForm@N@Part[out[[-1]],11],
"                  lhs(3)  = " <> ToString@FortranForm@N@Part[out[[-1]],12],
"                  lhs(4)  = " <> ToString@FortranForm@N@Part[out[[-1]],13],
"                  lhs(5)  = " <> ToString@FortranForm@N@Part[out[[-1]],14],
"                  return",
"              case (3)",
"                  lhs(-2) = " <> ToString@FortranForm@N@Part[out[[-1]],15],
"                  lhs(-1) = " <> ToString@FortranForm@N@Part[out[[-1]],16],
"                  lhs(0)  = " <> ToString@FortranForm@N@Part[out[[-1]],17],
"                  lhs(1)  = " <> ToString@FortranForm@N@Part[out[[-1]],18],
"                  lhs(2)  = " <> ToString@FortranForm@N@Part[out[[-1]],19],
"                  lhs(3)  = " <> ToString@FortranForm@N@Part[out[[-1]],20],
"                  lhs(4)  = " <> ToString@FortranForm@N@Part[out[[-1]],21],
"                  return",
"              case (4)",
"                  lhs(-3) = " <> ToString@FortranForm@N@Part[out[[-1]],22],
"                  lhs(-2) = " <> ToString@FortranForm@N@Part[out[[-1]],23],
"                  lhs(-1) = " <> ToString@FortranForm@N@Part[out[[-1]],24],
"                  lhs(0)  = " <> ToString@FortranForm@N@Part[out[[-1]],25],
"                  lhs(1)  = " <> ToString@FortranForm@N@Part[out[[-1]],26],
"                  lhs(2)  = " <> ToString@FortranForm@N@Part[out[[-1]],27],
"                  lhs(3)  = " <> ToString@FortranForm@N@Part[out[[-1]],28],
"                  return",
"              case (5)",
"                  lhs(-4) = " <> ToString@FortranForm@N@Part[out[[-1]],29],
"                  lhs(-3) = " <> ToString@FortranForm@N@Part[out[[-1]],30],
"                  lhs(-2) = " <> ToString@FortranForm@N@Part[out[[-1]],31],
"                  lhs(-1) = " <> ToString@FortranForm@N@Part[out[[-1]],32],
"                  lhs(0)  = " <> ToString@FortranForm@N@Part[out[[-1]],33],
"                  lhs(1)  = " <> ToString@FortranForm@N@Part[out[[-1]],34],
"                  lhs(2)  = " <> ToString@FortranForm@N@Part[out[[-1]],35],
"                  return",
"              end select",
"          case (rwall)",
"              select case (bpt)",
"              case (1)",
"                  rhs(0)  = " <> ToString@FortranForm@N@Part[-out[[-1]], 1],
"                  rhs(-1) = " <> ToString@FortranForm@N@Part[-out[[-1]], 2],
"                  rhs(-2) = " <> ToString@FortranForm@N@Part[-out[[-1]], 3],
"                  rhs(-3) = " <> ToString@FortranForm@N@Part[-out[[-1]], 4],
"                  rhs(-4) = " <> ToString@FortranForm@N@Part[-out[[-1]], 5],
"                  rhs(-5) = " <> ToString@FortranForm@N@Part[-out[[-1]], 6],
"                  rhs(-6) = " <> ToString@FortranForm@N@Part[-out[[-1]], 7],
"                  return",
"              case (2)",
"                  rhs(1)  = " <> ToString@FortranForm@N@Part[-out[[-1]], 8],
"                  rhs(0)  = " <> ToString@FortranForm@N@Part[-out[[-1]], 9],
"                  rhs(-1) = " <> ToString@FortranForm@N@Part[-out[[-1]],10],
"                  rhs(-2) = " <> ToString@FortranForm@N@Part[-out[[-1]],11],
"                  rhs(-3) = " <> ToString@FortranForm@N@Part[-out[[-1]],12],
"                  rhs(-4) = " <> ToString@FortranForm@N@Part[-out[[-1]],13],
"                  rhs(-5) = " <> ToString@FortranForm@N@Part[-out[[-1]],14],
"                  return",
"              case (3)",
"                  rhs(2)  = " <> ToString@FortranForm@N@Part[-out[[-1]],15],
"                  rhs(1)  = " <> ToString@FortranForm@N@Part[-out[[-1]],16],
"                  rhs(0)  = " <> ToString@FortranForm@N@Part[-out[[-1]],17],
"                  rhs(-1) = " <> ToString@FortranForm@N@Part[-out[[-1]],18],
"                  rhs(-2) = " <> ToString@FortranForm@N@Part[-out[[-1]],19],
"                  rhs(-3) = " <> ToString@FortranForm@N@Part[-out[[-1]],20],
"                  rhs(-4) = " <> ToString@FortranForm@N@Part[-out[[-1]],21],
"                  return",
"              case (4)",
"                  rhs(3)  = " <> ToString@FortranForm@N@Part[-out[[-1]],22],
"                  rhs(2)  = " <> ToString@FortranForm@N@Part[-out[[-1]],23],
"                  rhs(1)  = " <> ToString@FortranForm@N@Part[-out[[-1]],24],
"                  rhs(0)  = " <> ToString@FortranForm@N@Part[-out[[-1]],25],
"                  rhs(-1) = " <> ToString@FortranForm@N@Part[-out[[-1]],26],
"                  rhs(-2) = " <> ToString@FortranForm@N@Part[-out[[-1]],27],
"                  rhs(-3) = " <> ToString@FortranForm@N@Part[-out[[-1]],28],
"                  return",
"              case (5)",
"                  rhs(4)  = " <> ToString@FortranForm@N@Part[-out[[-1]],29],
"                  rhs(3)  = " <> ToString@FortranForm@N@Part[-out[[-1]],30],
"                  rhs(2)  = " <> ToString@FortranForm@N@Part[-out[[-1]],31],
"                  rhs(1)  = " <> ToString@FortranForm@N@Part[-out[[-1]],32],
"                  rhs(0)  = " <> ToString@FortranForm@N@Part[-out[[-1]],33],
"                  rhs(-1) = " <> ToString@FortranForm@N@Part[-out[[-1]],34],
"                  rhs(-2) = " <> ToString@FortranForm@N@Part[-out[[-1]],35],
"                  return",
"              end select",
"          end select",
"    end subroutine dirichlet_sbp"}
] // Flatten // Export[$stream, #, "Table"] &
