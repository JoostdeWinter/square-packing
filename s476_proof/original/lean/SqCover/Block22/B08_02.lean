import SqCheck.Data22
namespace SqCover.Block22
set_option maxHeartbeats 0 in
theorem c_8_2 : checkCell T22 noSkip 200 8 2 = true := by native_decide
set_option maxHeartbeats 0 in
theorem c_8_3 : checkCell T22 noSkip 200 8 3 = true := by native_decide
end SqCover.Block22
