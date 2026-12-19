#include "roundtrip.h"

#include <wirehair/wirehair_v3.h>

int main()
{
    if (wirehair_v3_result_string(WirehairV3_Success) == 0) {
        return 1;
    }
    return wirehair_package_round_trip();
}
