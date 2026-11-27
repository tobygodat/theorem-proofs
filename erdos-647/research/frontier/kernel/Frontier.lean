import Structural
open ArithmeticFunction
namespace Erdos647Frontier
set_option maxRecDepth 120000
set_option maxHeartbeats 0
private def table : Array (ℕ × ℕ) := #[(46,4),(93,4),(32,6),(58,4),(106,4),(51,4),(23,2),(68,6),(34,4),(57,4),(17,2),(38,4),(76,6),(19,2),(53,2),(29,2),(114,8),(74,4),(37,2),(82,4),(43,2),(85,4),(164,6),(145,4),(69,4),(148,6),(171,6),(202,4),(138,8),(31,2),(102,8),(62,4),(111,4),(123,4),(67,2),(142,4),(61,2),(71,2),(177,4),(186,8),(86,4),(95,4),(47,2),(192,14),(41,2),(122,4),(153,6),(235,4),(125,4),(94,4),(261,6),(304,10),(101,2),(116,6),(498,8),(59,2),(179,2),(279,6),(73,2),(190,8),(155,4),(89,2),(115,4),(295,4),(207,6),(97,2),(381,4),(92,6),(124,6),(604,6),(83,2),(146,4),(159,4),(87,4),(174,8),(358,4),(305,4),(158,4),(205,4),(272,10),(170,8),(139,2),(141,4),(129,4),(282,8),(113,2),(236,6),(185,4),(342,12),(79,2),(134,4),(215,4),(127,2),(103,2),(131,2),(166,4),(118,4),(269,2),(109,2),(151,2),(107,2),(387,6),(250,8),(254,4),(590,8),(163,2),(246,8),(214,4),(258,8),(212,6),(310,8),(157,2),(149,2),(478,4)]
private def entry (i : ℕ) : ℕ × ℕ := table[i]!
private theorem values : ∀ j : Fin 114, (entry j.val).2 ≤ (sigma 0) (entry j.val).1 := by decide

private def good (n : ℕ) (e : ℕ × ℕ) : Prop :=
  let d := e.1
  let k := n % d
  0 < d ∧ 1 ≤ k ∧ k ≤ n ∧ n - k = d * ((n-k)/d) ∧ d < (n-k)/d ∧ k + 2 < 2*e.2
private instance (n : ℕ) (e : ℕ × ℕ) : Decidable (good n e) := by unfold good; infer_instance


private def Covered (start width : ℕ) : Prop :=
  ∀ a, start ≤ a → a < start + width → ¬ Erdos647Mod.Cand (360360 * a)

private theorem of_rows {start width : ℕ} (row : Fin width → ℕ)
    (check : ∀ i : Fin width, row i < 114 ∧ good (360360 * (start + i.val)) (entry (row i))) :
    Covered start width := by
  intro a hlo hhi cand
  let i : Fin width := ⟨a-start, by omega⟩
  obtain ⟨hj, hg⟩ := check i
  have hi : start + i.val = a := by dsimp [i]; omega
  rw [hi] at hg
  obtain ⟨hd, hk, hkn, he, hbig, hgt⟩ := hg
  have hv := values ⟨row i, hj⟩
  exact Erdos647Mod.rung cand hk hkn hd he hbig
    (lt_of_lt_of_le hgt (Nat.mul_le_mul_left 2 hv))

private theorem merge {a l r : ℕ} (left : Covered a l) (right : Covered (a+l) r) :
    Covered a (l+r) := by
  intro b hb he
  by_cases h : b < a+l
  · exact left b hb h
  · exact right b (by omega) (by omega)

private def row0 : Array ℕ := #[0,1,2,3,4,5,6,7,8,9,2,10,11,12,2,13,14,15,2,8,16,17,2,18,7,8,2,19,10,6,2,11]
private theorem part0 : Covered 27750027750027751 32 := by
  apply of_rows (fun i => row0[i.val]!)
  decide

private def row1 : Array ℕ := #[20,21,13,22,8,23,2,5,24,7,2,25,11,10,15,9,26,27,2,3,6,13,2,28,5,0,2,29,18,3,10,11]
private theorem part1 : Covered 27750027750027783 32 := by
  apply of_rows (fun i => row1[i.val]!)
  decide

private def row2 : Array ℕ := #[30,31,2,21,19,11,2,32,13,5,2,6,8,16,2,10,0,30,2,33,17,9,2,8,11,12,29,13,0,8,2,34]
private theorem part2 : Covered 27750027750027815 32 := by
  apply of_rows (fun i => row2[i.val]!)
  decide

private def row3 : Array ℕ := #[10,18,6,35,36,11,2,0,15,37,2,11,12,3,13,38,39,10,2,0,40,41,2,3,11,6,2,9,5,42,2,8]
private theorem part3 : Covered 27750027750027847 32 := by
  apply of_rows (fun i => row3[i.val]!)
  decide

private def row4 : Array ℕ := #[43,13,10,30,24,15,2,44,41,45,2,11,46,5,2,7,6,11,2,10,13,0,2,47,29,16,2,8,1,48,2,40]
private theorem part4 : Covered 27750027750027879 32 := by
  apply of_rows (fun i => row4[i.val]!)
  decide

private def row5 : Array ℕ := #[7,8,15,4,10,12,2,13,49,17,2,18,8,50,2,5,44,11,2,51,9,10,2,29,0,31,13,1,52,8,6,15]
private theorem part5 : Covered 27750027750027911 32 := by
  apply of_rows (fun i => row5[i.val]!)
  decide

private def row6 : Array ℕ := #[5,41,2,8,11,53,10,9,30,24,2,12,20,13,2,0,18,5,2,7,8,6,29,10,31,44,2,42,15,11,2,8]
private theorem part6 : Covered 27750027750027943 32 := by
  apply of_rows (fun i => row6[i.val]!)
  decide

private def row7 : Array ℕ := #[13,3,2,54,14,8,2,41,10,30,2,3,6,9,2,55,8,0,2,13,56,29,2,20,16,10,2,31,28,11,2,53]
private theorem part7 : Covered 27750027750027975 32 := by
  apply of_rows (fun i => row7[i.val]!)
  decide

private def row8 : Array ℕ := #[9,8,2,6,5,57,13,8,0,25,10,30,30,17,2,21,11,19,2,9,29,5,15,7,8,13,6,10,30,58,2,0]
private theorem part8 : Covered 27750027750028007 32 := by
  apply of_rows (fun i => row8[i.val]!)
  decide

private def row9 : Array ℕ := #[21,52,2,8,59,3,2,26,34,8,2,44,10,30,2,19,16,6,2,15,8,31,2,5,3,42,2,60,11,10,2,13]
private theorem part9 : Covered 27750027750028039 32 := by
  apply of_rows (fun i => row9[i.val]!)
  decide

private def row10 : Array ℕ := #[45,61,2,16,16,8,2,62,6,11,2,8,9,20,10,11,15,63,13,24,44,3,2,17,36,0,2,7,8,59,2,10]
private theorem part10 : Covered 27750027750028071 32 := by
  apply of_rows (fun i => row10[i.val]!)
  decide

private def row11 : Array ℕ := #[30,30,2,12,18,13,2,8,42,40,2,34,7,15,2,11,10,29,2,31,64,11,6,31,13,28,2,0,3,44,2,41]
private theorem part11 : Covered 27750027750028103 32 := by
  apply of_rows (fun i => row11[i.val]!)
  decide

private def row12 : Array ℕ := #[65,10,2,14,66,9,2,0,11,8,15,13,5,6,2,8,29,67,10,49,40,11,2,42,9,3,2,11,12,5,13,7]
private theorem part12 : Covered 27750027750028135 32 := by
  apply of_rows (fun i => row12[i.val]!)
  decide

private def row13 : Array ℕ := #[8,17,2,10,6,41,2,15,11,0,2,8,3,53,2,29,7,13,2,1,10,0,2,60,14,21,2,6,8,68,2,5]
private theorem part13 : Covered 27750027750028167 32 := by
  apply of_rows (fun i => row13[i.val]!)
  decide

private def row14 : Array ℕ := #[0,11,2,69,13,10,2,30,16,3,2,41,0,8,29,44,5,9,6,8,11,12,10,13,30,70,2,55,16,24,2,71]
private theorem part14 : Covered 27750027750028199 32 := by
  apply of_rows (fun i => row14[i.val]!)
  decide

private def row15 : Array ℕ := #[46,15,2,0,8,72,2,10,12,6,13,17,21,29,2,8,3,34,2,31,11,8,2,9,10,20,2,12,19,13,15,62]
private theorem part15 : Covered 27750027750028231 32 := by
  apply of_rows (fun i => row15[i.val]!)
  decide

private def row16 : Array ℕ := #[6,16,2,5,67,0,2,11,73,10,2,24,29,11,2,36,13,8,2,37,5,40,2,6,74,75,10,15,0,18,2,21]
private theorem part16 : Covered 27750027750028263 32 := by
  apply of_rows (fun i => row16[i.val]!)
  decide

private def row17 : Array ℕ := #[11,44,2,13,20,5,2,7,8,76,2,10,70,11,6,1,9,31,2,8,34,17,13,77,15,8,2,16,10,3,2,0]
private theorem part17 : Covered 27750027750028295 32 := by
  apply of_rows (fun i => row17[i.val]!)
  decide

private def row18 : Array ℕ := #[11,58,2,9,8,6,2,5,28,13,29,4,36,10,2,20,31,55,2,11,35,15,2,14,5,11,2,8,13,78,10,73]
private theorem part18 : Covered 27750027750028327 32 := by
  apply of_rows (fun i => row18[i.val]!)
  decide

private def row19 : Array ℕ := #[67,0,2,21,3,17,2,18,33,29,2,31,8,0,2,10,30,49,15,6,21,79,2,8,0,11,2,25,9,8,2,11]
private theorem part19 : Covered 27750027750028359 32 := by
  apply of_rows (fun i => row19[i.val]!)
  decide

private def row20 : Array ℕ := #[10,3,13,28,0,21,2,16,29,36,6,5,18,7,2,15,60,10,2,12,3,13,2,32,80,8,2,0,44,81,2,8]
private theorem part20 : Covered 27750027750028391 32 := by
  apply of_rows (fun i => row20[i.val]!)
  decide

private def row21 : Array ℕ := #[19,6,10,40,17,11,2,29,13,31,2,19,15,5,2,7,8,18,2,10,30,9,2,62,6,12,2,13,67,0,2,16]
private theorem part21 : Covered 27750027750028423 32 := by
  apply of_rows (fun i => row21[i.val]!)
  decide

private def row22 : Array ℕ := #[7,8,2,24,10,11,29,55,9,15,2,11,8,64,13,6,20,7,2,58,0,10,2,30,11,59,2,9,49,8,2,12]
private theorem part22 : Covered 27750027750028455 32 := by
  apply of_rows (fun i => row22[i.val]!)
  decide

private def row23 : Array ℕ := #[0,13,2,8,64,29,10,31,37,1,2,11,40,82,2,26,73,11,2,7,13,3,2,10,30,17,2,18,21,6,2,8]
private theorem part23 : Covered 27750027750028487 32 := by
  apply of_rows (fun i => row23[i.val]!)
  decide

private def row24 : Array ℕ := #[28,9,2,15,29,8,2,13,10,30,2,49,16,21,2,42,8,11,2,5,6,7,2,11,12,10,13,19,58,74,2,24]
private theorem part24 : Covered 27750027750028519 32 := by
  apply of_rows (fun i => row24[i.val]!)
  decide

private def row25 : Array ℕ := #[15,8,2,29,11,0,2,8,45,31,10,6,30,13,2,3,0,16,2,83,41,5,2,11,8,74,2,10,0,15,2,84]
private theorem part25 : Covered 27750027750028551 32 := by
  apply of_rows (fun i => row25[i.val]!)
  decide

private def row26 : Array ℕ := #[13,62,6,8,31,18,2,0,31,8,2,85,10,9,2,19,11,20,2,13,8,86,2,5,16,6,15,87,49,10,2,3]
private theorem part26 : Covered 27750027750028583 32 := by
  apply of_rows (fun i => row26[i.val]!)
  decide

private def row27 : Array ℕ := #[14,29,2,11,24,8,13,31,5,44,2,8,88,42,10,30,6,89,2,9,67,0,2,15,55,13,2,7,8,36,2,10]
private theorem part27 : Covered 27750027750028615 32 := by
  apply of_rows (fun i => row27[i.val]!)
  decide

private def row28 : Array ℕ := #[29,0,2,11,21,90,2,6,60,11,2,67,13,8,2,18,10,30,2,41,15,14,2,28,8,9,2,5,11,7,6,13]
private theorem part28 : Covered 27750027750028647 32 := by
  apply of_rows (fun i => row28[i.val]!)
  decide

private def row29 : Array ℕ := #[43,10,2,0,16,31,2,20,23,8,2,46,5,68,2,8,12,15,10,55,18,6,2,21,28,67,2,44,11,5,29,9]
private theorem part29 : Covered 27750027750028679 32 := by
  apply of_rows (fun i => row29[i.val]!)
  decide

private def row30 : Array ℕ := #[8,91,2,10,31,13,2,49,21,16,2,8,6,92,15,11,7,8,2,3,10,11,2,24,13,18,2,77,8,29,2,5]
private theorem part30 : Covered 27750027750028711 32 := by
  apply of_rows (fun i => row30[i.val]!)
  decide

private def row31 : Array ℕ := #[43,7,2,6,44,10,2,67,11,12,2,13,45,8,2,16,5,17,2,8,0,11,10,36,9,62,6,11,29,20,13,0]
private theorem part31 : Covered 27750027750028743 32 := by
  apply of_rows (fun i => row31[i.val]!)
  decide

private def row32 : Array ℕ := #[1,5,2,7,8,24,2,10,15,34,2,0,21,44,2,8,62,13,2,93,7,8,2,3,10,40,2,29,24,31,2,1]
private theorem part32 : Covered 27750027750028775 32 := by
  apply of_rows (fun i => row32[i.val]!)
  decide

private def row33 : Array ℕ := #[8,11,2,18,13,15,2,65,6,10,2,41,67,0,2,73,4,8,2,24,11,12,2,13,28,0,10,17,31,64,2,6]
private theorem part33 : Covered 27750027750028807 32 := by
  apply of_rows (fun i => row33[i.val]!)
  decide

private def row34 : Array ℕ := #[31,11,15,67,0,5,2,11,8,52,13,10,34,30,2,16,0,3,2,8,11,62,6,9,42,29,2,0,10,13,2,15]
private theorem part34 : Covered 27750027750028839 32 := by
  apply of_rows (fun i => row34[i.val]!)
  decide

private def row35 : Array ℕ := #[17,24,2,19,8,4,2,11,94,14,2,17,62,10,2,40,13,36,2,23,16,8,2,41,29,77,2,8,15,9,10,30]
private theorem part35 : Covered 27750027750028871 32 := by
  apply of_rows (fun i => row35[i.val]!)
  decide

private def row36 : Array ℕ := #[11,3,2,13,6,17,2,42,44,0,2,3,8,11,2,10,9,30,2,11,12,0,13,29,43,15,2,6,7,8,2,55]
private theorem part36 : Covered 27750027750028903 32 := by
  apply of_rows (fun i => row36[i.val]!)
  decide

private def row37 : Array ℕ := #[10,30,2,9,26,21,2,12,8,13,2,5,0,7,2,77,41,10,6,11,95,17,15,18,31,8,2,3,13,24,2,8]
private theorem part37 : Covered 27750027750028935 32 := by
  apply of_rows (fun i => row37[i.val]!)
  decide

private def row38 : Array ℕ := #[19,16,10,0,70,3,2,21,62,6,2,96,11,5,2,13,8,97,2,10,20,29,2,31,3,11,2,8,18,73,2,11]
private theorem part38 : Covered 27750027750028967 32 := by
  apply of_rows (fun i => row38[i.val]!)
  decide

private def row39 : Array ℕ := #[6,8,13,68,10,0,2,32,98,19,2,36,8,99,2,5,15,0,2,12,29,10,2,6,1,16,2,67,0,8,2,11]
private theorem part39 : Covered 27750027750028999 32 := by
  apply of_rows (fun i => row39[i.val]!)
  decide

private def row40 : Array ℕ := #[5,18,2,8,4,11,10,19,13,74,2,21,100,15,6,41,49,5,2,29,8,9,2,10,11,31,2,13,3,45,2,8]
private theorem part40 : Covered 27750027750029031 32 := by
  apply of_rows (fun i => row40[i.val]!)
  decide

private def row41 : Array ℕ := #[37,33,2,64,7,6,2,74,10,67,15,11,44,21,13,3,8,4,29,5,31,7,2,83,11,10,2,9,6,14,2,12]
private theorem part41 : Covered 27750027750029063 32 := by
  apply of_rows (fun i => row41[i.val]!)
  decide

private def row42 : Array ℕ := #[67,13,2,42,5,16,2,15,41,17,10,18,3,0,2,21,55,29,2,6,13,44,2,31,8,19,2,10,30,30,2,68]
private theorem part42 : Covered 27750027750029095 32 := by
  apply of_rows (fun i => row42[i.val]!)
  decide

private def row43 : Array ℕ := #[21,9,2,8,15,36,2,13,7,8,6,16,10,61,2,0,29,11,2,3,8,24,2,11,12,7,13,0,96,10,2,30]
private theorem part43 : Covered 27750027750029127 32 := by
  apply of_rows (fun i => row43[i.val]!)
  decide

private def row44 : Array ℕ := #[20,6,2,79,11,8,2,9,5,101,2,8,24,13,10,29,3,31,2,17,41,18,2,11,6,5,2,34,8,11,15,10]
private theorem part44 : Covered 27750027750029159 32 := by
  apply of_rows (fun i => row44[i.val]!)
  decide

private def row45 : Array ℕ := #[13,42,2,3,21,16,2,8,73,0,2,20,7,8,29,6,10,12,2,13,0,21,2,16,8,102,2,15,68,11,2,49]
private theorem part45 : Covered 27750027750029191 32 := by
  apply of_rows (fun i => row45[i.val]!)
  decide

private def row46 : Array ℕ := #[0,10,2,11,12,73,13,40,80,8,2,0,5,29,2,8,11,24,10,9,19,60,2,0,15,13,2,68,14,6,2,18]
private theorem part46 : Covered 27750027750029223 32 := by
  apply of_rows (fun i => row46[i.val]!)
  decide

private def row47 : Array ℕ := #[8,67,2,10,30,30,2,3,24,11,2,8,13,28,2,35,7,8,2,41,10,15,2,17,67,44,2,49,8,12,2,13]
private theorem part47 : Covered 27750027750029255 32 := by
  apply of_rows (fun i => row47[i.val]!)
  decide

private def row48 : Array ℕ := #[95,20,2,16,18,10,2,30,19,11,2,6,9,8,2,11,0,14,13,8,103,48,10,3,30,41,2,21,11,40,2,9]
private theorem part48 : Covered 27750027750029287 32 := by
  apply of_rows (fun i => row48[i.val]!)
  decide

private def row49 : Array ℕ := #[46,5,6,7,8,13,2,10,30,18,29,74,20,24,2,15,31,19,2,0,3,8,2,96,10,6,2,82,55,21,2,58]
private theorem part49 : Covered 27750027750029319 32 := by
  apply of_rows (fun i => row49[i.val]!)
  decide

private def row50 : Array ℕ := #[8,17,2,5,24,9,2,48,11,10,2,13,15,1,2,31,6,8,2,28,5,11,2,8,9,36,10,11,12,42,13,21]
private theorem part50 : Covered 27750027750029351 32 := by
  apply of_rows (fun i => row50[i.val]!)
  decide

private def row51 : Array ℕ := #[48,0,2,70,34,5,2,6,29,15,2,10,0,65,2,12,21,13,2,8,44,16,2,55,0,8,2,11,10,30,6,26]
private theorem part51 : Covered 27750027750029383 32 := by
  apply of_rows (fun i => row51[i.val]!)
  decide

private def row52 : Array ℕ := #[40,11,2,0,13,104,15,29,58,31,2,3,42,10,2,0,73,9,2,105,11,6,2,13,18,67,2,8,98,44,10,30]
private theorem part52 : Covered 27750027750029415 32 := by
  apply of_rows (fun i => row52[i.val]!)
  decide

private def row53 : Array ℕ := #[24,11,2,15,9,28,29,11,3,5,13,7,6,20,2,10,14,0,2,102,11,59,2,8,100,46,2,42,7,13,2,106]
private theorem part53 : Covered 27750027750029447 32 := by
  apply of_rows (fun i => row53[i.val]!)
  decide

private def row54 : Array ℕ := #[10,30,2,6,41,29,2,11,8,40,2,5,107,11,2,3,13,10,2,36,0,17,2,41,20,8,6,46,5,15,2,8]
private theorem part54 : Covered 27750027750029479 32 := by
  apply of_rows (fun i => row54[i.val]!)
  decide

private def row55 : Array ℕ := #[11,12,10,13,29,14,2,21,1,80,2,0,3,11,2,44,8,6,2,10,12,67,13,94,21,95,15,8,24,41,2,3]
private theorem part55 : Covered 27750027750029511 32 := by
  apply of_rows (fun i => row55[i.val]!)
  decide

private def row56 : Array ℕ := #[11,8,2,29,10,31,2,18,6,13,2,28,8,0,2,5,36,7,2,11,74,10,2,15,44,11,2,25,13,8,2,6]
private theorem part56 : Covered 27750027750029543 32 := by
  apply of_rows (fun i => row56[i.val]!)
  decide

private def row57 : Array ℕ := #[5,73,29,8,0,89,10,19,55,9,2,21,18,34,2,13,0,5,2,7,15,62,6,10,30,11,2,0,9,26,2,8]
private theorem part57 : Covered 27750027750029575 32 := by
  apply of_rows (fun i => row57[i.val]!)
  decide

private def row58 : Array ℕ := #[12,29,13,3,7,8,2,0,10,41,2,93,11,6,2,14,8,15,2,5,96,13,2,40,24,10,2,73,70,28,2,11]
private theorem part58 : Covered 27750027750029607 32 := by
  apply of_rows (fun i => row58[i.val]!)
  decide

private def row59 : Array ℕ := #[29,8,2,55,6,11,2,8,13,0,10,30,30,16,15,24,34,52,2,3,17,0,2,42,8,12,2,10,30,3,2,29]
private theorem part59 : Covered 27750027750029639 32 := by
  apply of_rows (fun i => row59[i.val]!)
  decide

private def row60 : Array ℕ := #[0,31,2,8,20,11,2,60,9,8,2,15,10,30,13,96,3,21,6,44,8,73,2,0,11,7,2,18,26,10,29,37]
private theorem part60 : Covered 27750027750029671 32 := by
  apply of_rows (fun i => row60[i.val]!)
  decide

private def row61 : Array ℕ := #[31,13,2,0,31,8,2,46,15,6,2,8,58,3,10,20,30,11,2,34,13,4,2,3,16,5,2,7,8,29,2,10]
private theorem part61 : Covered 27750027750029703 32 := by
  apply of_rows (fun i => row61[i.val]!)
  decide

private def row62 : Array ℕ := #[6,9,2,31,11,15,2,13,43,46,2,24,7,8,2,73,10,11,2,22,9,42,2,6,8,55,13,5,29,7,2,16]
private theorem part62 : Covered 27750027750029735 32 := by
  apply of_rows (fun i => row62[i.val]!)
  decide

private def row63 : Array ℕ := #[1,10,15,17,11,18,2,9,0,8,2,12,5,13,6,8,32,3,10,0,19,58,2,11,90,24,2,29,90,11,2,15]
private theorem part63 : Covered 27750027750029767 32 := by
  apply of_rows (fun i => row63[i.val]!)
  decide

private def row64 : Array ℕ := #[13,31,2,10,42,6,2,41,17,73,2,8,108,9,2,96,11,8,2,13,10,30,2,4,16,21,29,62,6,11,2,5]
private theorem part64 : Covered 27750027750029799 32 := by
  apply of_rows (fun i => row64[i.val]!)
  decide

private def row65 : Array ℕ := #[9,0,2,11,12,10,13,24,68,45,2,3,33,8,2,18,11,59,2,6,26,61,10,44,0,13,2,31,109,1,2,31]
private theorem part65 : Covered 27750027750029831 32 := by
  apply of_rows (fun i => row65[i.val]!)
  decide

private def row66 : Array ℕ := #[41,5,2,11,8,95,2,10,3,11,6,110,13,28,2,8,98,49,2,41,18,8,15,59,10,9,2,20,11,12,2,13]
private theorem part66 : Covered 27750027750029863 32 := by
  apply of_rows (fun i => row66[i.val]!)
  decide

private def row67 : Array ℕ := #[8,6,2,5,19,3,2,86,83,10,2,30,9,48,2,11,12,8,13,15,5,91,2,29,6,18,10,1,11,0,2,9]
private theorem part67 : Covered 27750027750029895 32 := by
  apply of_rows (fun i => row67[i.val]!)
  decide

private def row68 : Array ℕ := #[49,4,2,24,40,13,2,7,8,44,2,10,41,14,2,6,15,42,2,8,0,11,29,85,13,8,2,111,10,30,2,3]
private theorem part68 : Covered 27750027750029927 32 := by
  apply of_rows (fun i => row68[i.val]!)
  decide

private def row69 : Array ℕ := #[0,21,2,45,8,9,6,5,11,7,2,13,39,10,2,40,89,20,2,65,80,29,2,0,5,1,2,8,3,6,10,34]
private theorem part69 : Covered 27750027750029959 32 := by
  apply of_rows (fun i => row69[i.val]!)
  decide

private def row70 : Array ℕ := #[42,17,2,18,88,55,2,74,11,5,15,9,8,40,2,10,58,13,2,62,6,16,2,8,67,0,2,11,20,8,2,24]
private theorem part70 : Covered 27750027750029991 32 := by
  apply of_rows (fun i => row70[i.val]!)
  decide

private def row71 : Array ℕ := #[10,11,2,74,13,0,2,15,8,16,2,6,3,7,2,42,0,10,2,29,11,31,2,13,36,8,2,70,0,39,2,8]
private theorem part71 : Covered 27750027750030023 32 := by
  apply of_rows (fun i => row71[i.val]!)
  decide

private def row72 : Array ℕ := #[55,11,10,30,15,40,2,11,12,3,13,17,46,18,2,7,8,41,29,10,11,30,2,9,31,6,2,8,48,13,2,105]
private theorem part72 : Covered 27750027750030055 32 := by
  apply of_rows (fun i => row72[i.val]!)
  decide

private def row73 : Array ℕ := #[7,15,2,40,10,17,2,11,4,21,2,73,8,11,2,5,13,29,2,31,67,10,2,31,112,60,2,55,19,8,15,68]
private theorem part73 : Covered 27750027750030087 32 := by
  apply of_rows (fun i => row73[i.val]!)
  decide

private def row74 : Array ℕ := #[11,0,2,13,53,34,10,6,73,37,2,21,0,11,2,106,29,5,2,11,8,17,13,10,0,30,2,15,21,20,6,8]
private theorem part74 : Covered 27750027750030119 32 := by
  apply of_rows (fun i => row74[i.val]!)
  decide

private def row75 : Array ℕ := #[11,14,2,0,7,8,2,12,10,13,2,49,38,21,2,29,8,31,2,11,62,6,2,60,15,10,2,30,13,3,2,44]
private theorem part75 : Covered 27750027750030151 32 := by
  apply of_rows (fun i => row75[i.val]!)
  decide

private def row76 : Array ℕ := #[24,8,2,19,5,28,2,8,20,9,10,30,6,12,29,13,31,0,2,16,31,15,2,7,8,11,2,10,9,0,2,11]
private theorem part76 : Covered 27750027750030183 32 := by
  apply of_rows (fun i => row76[i.val]!)
  decide

private def row77 : Array ℕ := #[12,18,13,6,3,100,2,67,44,8,2,42,10,29,2,9,26,55,15,20,8,13,2,5,53,7,6,68,73,10,2,11]
private theorem part77 : Covered 27750027750030215 32 := by
  apply of_rows (fun i => row77[i.val]!)
  decide

private def row78 : Array ℕ := #[83,3,2,72,17,8,2,4,13,49,2,8,29,16,10,15,1,6,2,21,3,9,2,37,11,5,2,13,8,96,2,10]
private theorem part78 : Covered 27750027750030247 32 := by
  apply of_rows (fun i => row78[i.val]!)
  decide

private def row79 : Array ℕ := #[19,30,2,23,21,11,2,8,6,17,2,29,15,8,13,1,10,3,2,24,58,21,2,80,8,0,2,5,4,7,2,6]
private theorem part79 : Covered 27750027750030279 32 := by
  apply of_rows (fun i => row79[i.val]!)
  decide

private def row80 : Array ℕ := #[14,10,2,17,0,49,2,40,41,15,29,11,5,78,2,8,18,11,10,73,13,62,6,21,3,16,2,0,93,5,2,7]
private theorem part80 : Covered 27750027750030311 32 := by
  apply of_rows (fun i => row80[i.val]!)
  decide

private def row81 : Array ℕ := #[8,9,2,10,11,12,15,13,17,29,2,8,16,6,2,31,7,8,2,17,10,18,2,11,42,21,13,89,8,58,2,5]
private theorem part81 : Covered 27750027750030343 32 := by
  apply of_rows (fun i => row81[i.val]!)
  decide

private def row82 : Array ℕ := #[32,7,2,15,6,10,2,9,29,0,2,12,44,13,2,24,5,34,2,8,41,0,10,11,17,64,2,6,74,11,2,20]
private theorem part82 : Covered 27750027750030375 32 := by
  apply of_rows (fun i => row82[i.val]!)
  decide

private def row83 : Array ℕ := #[13,5,2,7,8,3,2,10,30,31,2,1,0,9,2,8,11,12,6,13,7,8,2,0,10,19,2,40,113,15,2,18]
private theorem part83 : Covered 27750027750030407 32 := by
  apply of_rows (fun i => row83[i.val]!)
  decide

private def row84 : Array ℕ := #[8,26,2,11,12,7,13,73,31,10,2,30,3,67,2,107,11,8,2,9,5,87,2,8,65,13,10,30,30,55,2,14]
private theorem part84 : Covered 27750027750030439 32 := by
  apply of_rows (fun i => row84[i.val]!)
  decide

private def row85 : Array ℕ := #[6,80,2,11,18,29,2,31,8,11,2,10,13,19,2,32,21,0,2,8,49,20,2,6,7,8,2,67,10,12,2,13]
private theorem part85 : Covered 27750027750030471 32 := by
  apply of_rows (fun i => row85[i.val]!)
  decide

private def row86 : Array ℕ := #[43,21,2,16,29,42,2,44,0,18,2,19,9,10,6,11,12,40,13,0,15,8,2]
private theorem part86 : Covered 27750027750030503 23 := by
  apply of_rows (fun i => row86[i.val]!)
  decide

private theorem allCovered : Covered 27750027750027751 2775 := (merge (merge (merge (merge (merge (merge (merge part0 part1) (merge part2 part3)) (merge (merge part4 part5) (merge part6 part7))) (merge (merge (merge part8 part9) (merge part10 part11)) (merge (merge part12 part13) (merge part14 part15)))) (merge (merge (merge (merge part16 part17) (merge part18 part19)) (merge (merge part20 part21) (merge part22 part23))) (merge (merge (merge part24 part25) (merge part26 part27)) (merge (merge part28 part29) (merge part30 part31))))) (merge (merge (merge (merge (merge part32 part33) (merge part34 part35)) (merge (merge part36 part37) (merge part38 part39))) (merge (merge (merge part40 part41) (merge part42 part43)) (merge (merge part44 part45) (merge part46 part47)))) (merge (merge (merge (merge part48 part49) (merge part50 part51)) (merge (merge part52 part53) (merge part54 part55))) (merge (merge (merge part56 part57) (merge part58 part59)) (merge (merge part60 part61) (merge part62 part63)))))) (merge (merge (merge (merge (merge part64 part65) (merge part66 part67)) (merge (merge part68 part69) (merge part70 part71))) (merge (merge (merge part72 part73) (merge part74 part75)) (merge (merge part76 part77) (merge part78 part79)))) (merge (merge (merge part80 part81) (merge part82 part83)) (merge (merge part84 part85) part86))))

theorem no_candidate {n : ℕ} (hlo : 10000000000000000000000 < n) (hhi : n ≤ 10000000000001000000000) :
    ¬ (⨆ m : Fin n, (m : ℕ) + (sigma 0) (m : ℕ)) ≤ n+2 := by
  intro h
  have cand : Erdos647Mod.Cand n := by
    intro m hm
    let f : Fin n → ℕ := fun j => (j : ℕ) + (sigma 0) (j : ℕ)
    have hf : BddAbove (Set.range f) := (Set.finite_range f).bddAbove
    exact (le_ciSup hf (⟨m, hm⟩ : Fin n)).trans h
  obtain ⟨a, ha⟩ := Erdos647Mod.mod360360_of_cand (by omega) cand
  exact allCovered a (by omega) (by omega) (ha ▸ cand)
end Erdos647Frontier
#print axioms Erdos647Frontier.no_candidate
