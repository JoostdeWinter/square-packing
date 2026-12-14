// Shared geometry compiled once. Each invocation still runs in a fresh process.
#include "surface.hpp"
namespace tool_joint {
#define main entry_point
#include "joint.cpp"
#undef main
}
namespace tool_stripe {
#define main entry_point
#include "stripe.cpp"
#undef main
}
namespace tool_combine {
#define main entry_point
#include "combine.cpp"
#undef main
}
namespace tool_turns {
#define main entry_point
#include "turns.cpp"
#undef main
}
namespace tool_squeeze {
#define main entry_point
#include "squeeze.cpp"
#undef main
}
namespace tool_trim {
#define main entry_point
#include "trim.cpp"
#undef main
}
namespace tool_slice {
#define main entry_point
#include "slice.cpp"
#undef main
}
namespace tool_cap {
#define main entry_point
#include "cap.cpp"
#undef main
}
namespace tool_tighten {
#define main entry_point
#include "tighten.cpp"
#undef main
}

int main(int argc,char **argv){
    string mode=argv[0];
    mode=mode.substr(mode.find_last_of('/')+1);
    if(mode=="solve")return refine_command_line(argc,argv);
    if(mode=="joint")return tool_joint::entry_point(argc,argv);
    if(mode=="stripe")return tool_stripe::entry_point(argc,argv);
    if(mode=="combine")return tool_combine::entry_point(argc,argv);
    if(mode=="turns")return tool_turns::entry_point(argc,argv);
    if(mode=="squeeze")return tool_squeeze::entry_point(argc,argv);
    if(mode=="trim")return tool_trim::entry_point(argc,argv);
    if(mode=="slice")return tool_slice::entry_point(argc,argv);
    if(mode=="cap")return tool_cap::entry_point(argc,argv);
    if(mode=="tighten")return tool_tighten::entry_point(argc,argv);
    throw runtime_error("unknown audit command");
}
