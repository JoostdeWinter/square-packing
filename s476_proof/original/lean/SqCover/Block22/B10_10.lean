import SqCheck.Data22
namespace SqCover.Block22
set_option maxHeartbeats 0 in
theorem c_10_10 : checkCell T22 noSkip 200 10 10 = true := by native_decide
set_option maxHeartbeats 0 in
theorem c_10_11 : checkCell T22 noSkip 200 10 11 = true := by native_decide
end SqCover.Block22
