import SqCheck.Data22
namespace SqCover.Block22
set_option maxHeartbeats 0 in
theorem c_2_4 : checkCell T22 noSkip 200 2 4 = true := by native_decide
set_option maxHeartbeats 0 in
theorem c_2_5 : checkCell T22 noSkip 200 2 5 = true := by native_decide
end SqCover.Block22
