import SquareShell

/-! Kernel checks for the periodic divisor test and its application to the Erdős–Selfridge witness. -/

open Erdos647SquareShell

example : check 16 0 = true ∧ localCheck 16 17 = false ∧ C 16 (-16) = 10 := by decide

example : C 16 240 = 22 ∧ ArithmeticFunction.sigma 0 240 = 20 ∧
    C 16 255 = 8 ∧ C 16 256 = 9 ∧ C 16 257 = 2 := by decide

#print axioms Erdos647SquareShell.C_mono
#print axioms Erdos647SquareShell.S_periodic
#print axioms Erdos647SquareShell.C_eq_tau
#print axioms Erdos647SquareShell.adjacentCount
#print axioms Erdos647SquareShell.fixedLevelTies
#print axioms Erdos647SquareShell.witness_of_member
#print axioms Erdos647SquareShell.correction_tie
#print axioms Erdos647SquareShell.criterion
#print axioms Erdos647SquareShell.criterion44
#print axioms Erdos647SquareShell.H2_of_check
#print axioms Erdos647SquareShell.H2_of_localCheck
#print axioms Erdos647SquareShell.H2_of_prefix
#print axioms Erdos647SquareShell.H2_of_prefixCheck
