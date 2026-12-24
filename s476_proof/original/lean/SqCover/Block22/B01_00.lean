import SqCheck.Data22
namespace SqCover.Block22
set_option maxHeartbeats 0 in
theorem c_1_0 : checkCell T22 noSkip 200 1 0 = true := by native_decide
set_option maxHeartbeats 0 in
theorem c_1_1 : checkCell T22 noSkip 200 1 1 = true := by native_decide
end SqCover.Block22
