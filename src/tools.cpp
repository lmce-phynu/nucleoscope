#include <iostream>
#include <sstream>

#include "tools.h"

using namespace std;

//-----------------------------------------------------------------------------
string tools::errorMessage(string file,
                           string method,
                           int line,
                           string description)
{
  ostringstream str;
  str<<endl;
  str<<"  file:    "<<file<<endl;
  str<<"  method:  "<<method<<endl;
  str<<"  line:    "<<line<<endl;
  str<<"  problem: "<<description<<endl;
  return str.str();
}
