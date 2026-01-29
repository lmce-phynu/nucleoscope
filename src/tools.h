#ifndef TOOLS_H
#define TOOLS_H

#include <string>

//-----------------------------------------------------------------------------
/** \brief Macro that throws an error and prints the location
 */
#define ERROR(msg) { \
                     throw std::logic_error( \
                       tools::errorMessage( \
                         __FILE__, \
                         __FUNCTION__, \
                         __LINE__, \
                         msg) \
                     ); \
                   }


//-----------------------------------------------------------------------------
/** /brief A namespace with usefull functions for this project
 */
namespace tools
{
  std::string errorMessage(std::string file,
                           std::string function,
                           int line,
                           std::string description);
}

#endif
