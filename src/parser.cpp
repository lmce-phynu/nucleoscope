#include "parser.h"

using namespace std;


//------------------------------------------------------------------------------
void Parser::checkFile(string file)
{
  ifstream stream(file.c_str());
  if(!stream)
  {
    string msg = errorMsg(__FILE__,__FUNCTION__, "file " + file + " not found");
    throw invalid_argument(msg);
  }
}


//------------------------------------------------------------------------------
bool Parser::fileExists(string file)
{
  ifstream stream(file.c_str());
  return bool(stream);
}


//------------------------------------------------------------------------------
/**
 * \brief Dynamically test the endianess of the current machine
 */
bool Parser::isSystemLittleEndian()
{
    const int value { 0x01 };
    const void * address = static_cast<const void *>(&value);
    const unsigned char * least_significant_address = static_cast<const unsigned char *>(address);
    return (*least_significant_address == 0x01);
}
