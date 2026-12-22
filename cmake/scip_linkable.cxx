#include <scip/scip.h>

int main()
{
  SCIP * scip = nullptr;
  if (SCIPcreate(&scip) != SCIP_OKAY)
    return 1;
  SCIPfree(&scip);
  return 0;
}
