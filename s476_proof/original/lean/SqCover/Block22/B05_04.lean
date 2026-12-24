import SqCheck.Data22
namespace SqCover.Block22
set_option maxHeartbeats 0 in
theorem c_5_4 : checkCell T22 noSkip 200 5 4 = true := by native_decide
set_option maxHeartbeats 0 in
theorem c_5_5 : checkCell T22 noSkip 200 5 5 = true := by native_decide
end SqCover.Block22
