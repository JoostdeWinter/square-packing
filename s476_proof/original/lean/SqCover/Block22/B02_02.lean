import SqCheck.Data22
namespace SqCover.Block22
set_option maxHeartbeats 0 in
theorem c_2_2 : checkCell T22 noSkip 200 2 2 = true := by native_decide
set_option maxHeartbeats 0 in
theorem c_2_3 : checkCell T22 noSkip 200 2 3 = true := by native_decide
end SqCover.Block22
