#ifndef STRTOOLS_H
#define STRTOOLS_H

#include <cstring>
#include <vector>
#include <stdio.h>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <algorithm>

#include "defines.h"
#include "exceptions.h"


/** /brief A namespace with usefull methods to manipulate std::std::strings
 */
namespace strtools
{
  // A list methods
  std::vector<std::string> split(const std::string & str, char delim);

  std::vector<std::string> split(const std::string & str);

  char** strToArgv(int & myArgc, const std::string & str);

  std::vector<std::string> argToStr(int & myArgc, char** myArgv);

  std::string removeEndSpaces(const std::string &s);

  void splitPath(std::string path, std::string& dir, std::string& file);

  bool endsWith(const std::string& str, const std::string& suffix);

  std::string isoTypeToStr(const IsoType& type);


  // Other template methods

  //--------------------------------------------------------------------------
  /** /brief Cast from a std::string to a target type
   */
  template <typename T>
  static T fromStr(std::string str)
  {
    T tmp;
    std::istringstream ss(str);
    ss >> tmp;
    if(ss.fail())
    {
      std::string msg= std::string("Cannot parse: ")+str;
      throw invalid_argument(errorMsg(__FILE__,__FUNCTION__,msg));
    }
    return tmp;
  }


  //----------------------------------------------------------------------------
  /** /brief Cast from any type to a std::string
   */
  template <typename T>
  static std::string toStr(T i)
  {
    std::ostringstream oss;
    oss << i;
    return oss.str();
  }


  //----------------------------------------------------------------------------
  /** /brief Cast from any type to a std::string with some formatting
   */
  template <typename T>
  static std::string toStr(T i, char c, int width, bool scient = false)
  {
    std::ostringstream oss;
    oss << std::setfill(c) << std::setw(width);
    if(scient)
      oss << std::scientific << i;
    else
      oss << i;
    return oss.str();
  }


  //------------------------------------------------------------------------------
  /** /brief Serealize a vector of any type to a std::string with some formatting
   */
  template <typename T>
  static std::string toStr(std::vector<T> vec, std::string sep, int precision)
  {
    std::ostringstream vecStr;
    for (unsigned int j = 0; j< vec.size(); j++)
    {
      vecStr<<std::setprecision(precision)<<vec[j]<<sep;
    }
    return vecStr.str();
  }
  
} // end namespace

#endif
