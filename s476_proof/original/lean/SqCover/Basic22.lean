import SqCover.Theorem
import SqCheck.Data22

namespace SqCover.Checks22
open SqCover

theorem K22 : T22.K = 22 := by native_decide
theorem tab22 : tabOK T22 = true := by native_decide
theorem lin22 : linOK T22 = true := by native_decide
theorem mass22 : massOK T22 476 = true := by native_decide

#print axioms tab22
#print axioms lin22
#print axioms mass22
end SqCover.Checks22
