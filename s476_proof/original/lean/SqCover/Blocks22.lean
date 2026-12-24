import SqCover.Basic22
import SqCover.Cells22

namespace SqCover.Block22
open SqCover.Checks22

theorem verified : IsLeast {L : ℝ | Packs 476 L} 22 := by
  have r := rows_of_cells T22 K22 allCells
  have h := isLeast_of_tests (T:=T22) (n:=476) (by rw [K22]; norm_num) tab22 lin22 mass22 r
  rwa [K22] at h
#print axioms verified
end SqCover.Block22
