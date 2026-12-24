import SqCover.Block22.B00_00
import SqCover.Block22.B00_02
import SqCover.Block22.B00_04
import SqCover.Block22.B00_06
import SqCover.Block22.B00_08
import SqCover.Block22.B00_10
import SqCover.Block22.B01_00
import SqCover.Block22.B01_02
import SqCover.Block22.B01_04
import SqCover.Block22.B01_06
import SqCover.Block22.B01_08
import SqCover.Block22.B01_10
import SqCover.Block22.B02_00
import SqCover.Block22.B02_02
import SqCover.Block22.B02_04
import SqCover.Block22.B02_06
import SqCover.Block22.B02_08
import SqCover.Block22.B02_10
import SqCover.Block22.B03_00
import SqCover.Block22.B03_02
import SqCover.Block22.B03_04
import SqCover.Block22.B03_06
import SqCover.Block22.B03_08
import SqCover.Block22.B03_10
import SqCover.Block22.B04_00
import SqCover.Block22.B04_02
import SqCover.Block22.B04_04
import SqCover.Block22.B04_06
import SqCover.Block22.B04_08
import SqCover.Block22.B04_10
import SqCover.Block22.B05_00
import SqCover.Block22.B05_02
import SqCover.Block22.B05_04
import SqCover.Block22.B05_06
import SqCover.Block22.B05_08
import SqCover.Block22.B05_10
import SqCover.Block22.B06_00
import SqCover.Block22.B06_02
import SqCover.Block22.B06_04
import SqCover.Block22.B06_06
import SqCover.Block22.B06_08
import SqCover.Block22.B06_10
import SqCover.Block22.B07_00
import SqCover.Block22.B07_02
import SqCover.Block22.B07_04
import SqCover.Block22.B07_06
import SqCover.Block22.B07_08
import SqCover.Block22.B07_10
import SqCover.Block22.B08_00
import SqCover.Block22.B08_02
import SqCover.Block22.B08_04
import SqCover.Block22.B08_06
import SqCover.Block22.B08_08
import SqCover.Block22.B08_10
import SqCover.Block22.B09_00
import SqCover.Block22.B09_02
import SqCover.Block22.B09_04
import SqCover.Block22.B09_06
import SqCover.Block22.B09_08
import SqCover.Block22.B09_10
import SqCover.Block22.B10_00
import SqCover.Block22.B10_02
import SqCover.Block22.B10_04
import SqCover.Block22.B10_06
import SqCover.Block22.B10_08
import SqCover.Block22.B10_10
import SqCover.Block22.B11_00
import SqCover.Block22.B11_02
import SqCover.Block22.B11_04
import SqCover.Block22.B11_06
import SqCover.Block22.B11_08
import SqCover.Block22.B11_10

namespace SqCover.Block22
/-- Assemble the 144 tests using a fixed twelve-way elimination twice. -/
theorem twelve (P : Nat → Prop)
    (h0 : P 0)
    (h1 : P 1)
    (h2 : P 2)
    (h3 : P 3)
    (h4 : P 4)
    (h5 : P 5)
    (h6 : P 6)
    (h7 : P 7)
    (h8 : P 8)
    (h9 : P 9)
    (h10 : P 10)
    (h11 : P 11) :
    ∀ n < 12, P n := by
  intro n hn
  match n, hn with
  | 0, _ => exact h0
  | 1, _ => exact h1
  | 2, _ => exact h2
  | 3, _ => exact h3
  | 4, _ => exact h4
  | 5, _ => exact h5
  | 6, _ => exact h6
  | 7, _ => exact h7
  | 8, _ => exact h8
  | 9, _ => exact h9
  | 10, _ => exact h10
  | 11, _ => exact h11
  | n+12, h => exact absurd h (by omega)

theorem allCells : ∀ i < 12, ∀ j < 12, checkCell T22 noSkip 200 i j = true :=
  twelve (fun i => ∀ j < 12, checkCell T22 noSkip 200 i j = true)
    (twelve (fun j => checkCell T22 noSkip 200 0 j = true)
      c_0_0 c_0_1 c_0_2 c_0_3 c_0_4 c_0_5 c_0_6 c_0_7 c_0_8 c_0_9 c_0_10 c_0_11)
    (twelve (fun j => checkCell T22 noSkip 200 1 j = true)
      c_1_0 c_1_1 c_1_2 c_1_3 c_1_4 c_1_5 c_1_6 c_1_7 c_1_8 c_1_9 c_1_10 c_1_11)
    (twelve (fun j => checkCell T22 noSkip 200 2 j = true)
      c_2_0 c_2_1 c_2_2 c_2_3 c_2_4 c_2_5 c_2_6 c_2_7 c_2_8 c_2_9 c_2_10 c_2_11)
    (twelve (fun j => checkCell T22 noSkip 200 3 j = true)
      c_3_0 c_3_1 c_3_2 c_3_3 c_3_4 c_3_5 c_3_6 c_3_7 c_3_8 c_3_9 c_3_10 c_3_11)
    (twelve (fun j => checkCell T22 noSkip 200 4 j = true)
      c_4_0 c_4_1 c_4_2 c_4_3 c_4_4 c_4_5 c_4_6 c_4_7 c_4_8 c_4_9 c_4_10 c_4_11)
    (twelve (fun j => checkCell T22 noSkip 200 5 j = true)
      c_5_0 c_5_1 c_5_2 c_5_3 c_5_4 c_5_5 c_5_6 c_5_7 c_5_8 c_5_9 c_5_10 c_5_11)
    (twelve (fun j => checkCell T22 noSkip 200 6 j = true)
      c_6_0 c_6_1 c_6_2 c_6_3 c_6_4 c_6_5 c_6_6 c_6_7 c_6_8 c_6_9 c_6_10 c_6_11)
    (twelve (fun j => checkCell T22 noSkip 200 7 j = true)
      c_7_0 c_7_1 c_7_2 c_7_3 c_7_4 c_7_5 c_7_6 c_7_7 c_7_8 c_7_9 c_7_10 c_7_11)
    (twelve (fun j => checkCell T22 noSkip 200 8 j = true)
      c_8_0 c_8_1 c_8_2 c_8_3 c_8_4 c_8_5 c_8_6 c_8_7 c_8_8 c_8_9 c_8_10 c_8_11)
    (twelve (fun j => checkCell T22 noSkip 200 9 j = true)
      c_9_0 c_9_1 c_9_2 c_9_3 c_9_4 c_9_5 c_9_6 c_9_7 c_9_8 c_9_9 c_9_10 c_9_11)
    (twelve (fun j => checkCell T22 noSkip 200 10 j = true)
      c_10_0 c_10_1 c_10_2 c_10_3 c_10_4 c_10_5 c_10_6 c_10_7 c_10_8 c_10_9 c_10_10 c_10_11)
    (twelve (fun j => checkCell T22 noSkip 200 11 j = true)
      c_11_0 c_11_1 c_11_2 c_11_3 c_11_4 c_11_5 c_11_6 c_11_7 c_11_8 c_11_9 c_11_10 c_11_11)

theorem rows_of_cells (T : Tab) (hK : T.K = 22)
    (cells : ∀ i < 12, ∀ j < 12, checkCell T noSkip 200 i j = true) :
    ∀ i < T.K / 2 + 1, checkRow T noSkip 200 i = true := by
  simp only [checkRow, List.all_eq_true, List.mem_range, hK]
  exact cells
end SqCover.Block22
