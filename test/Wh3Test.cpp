#include "wirehair/wirehair_v3.h"
#include <cstdio>
int main() {
    std::printf("Wh3Test skeleton ready (active ISA=%s)\n",
                wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
    return 0;
}
