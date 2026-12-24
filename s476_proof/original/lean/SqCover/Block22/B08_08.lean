import SqCheck.Data22
namespace SqCover.Block22
set_option maxHeartbeats 0 in
theorem c_8_8 : checkCell T22 noSkip 200 8 8 = true := by native_decide
set_option maxHeartbeats 0 in
theorem c_8_9 : checkCell T22 noSkip 200 8 9 = true := by native_decide
end SqCover.Block22
