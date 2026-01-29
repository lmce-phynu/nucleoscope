#include "exceptions.h"

using namespace std;

//-----------------------------------------------------------------------------
string errorMsg(string file, string method, string content)
{
  ostringstream str;
  str<<"in"<<endl;
  str<<" file: "<<file<<endl;
  str<<" method: "<<method<<","<<endl;
  str<<content<<endl;
  return str.str();
}


