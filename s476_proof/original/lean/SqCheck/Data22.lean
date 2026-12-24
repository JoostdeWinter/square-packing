import SqCheck.Tables
/-! The certificate for `K = 22`. -/
namespace SqCover
def cert22 : String := include_str ".." / "certificates" / "cover_k22.txt"
def T22 : Tab := ofFinite cert22
end SqCover
