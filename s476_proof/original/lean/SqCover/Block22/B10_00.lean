import SqCheck.Data22
namespace SqCover.Block22
set_option maxHeartbeats 0 in
theorem c_10_0 : checkCell T22 noSkip 200 10 0 = true := by native_decide
set_option maxHeartbeats 0 in
theorem c_10_1 : checkCell T22 noSkip 200 10 1 = true := by native_decide
end SqCover.Block22
