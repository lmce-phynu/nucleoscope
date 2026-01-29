#ifndef PARSER_H
#define PARSER_H

#include <string>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <array>

#include "strtools.h"

/**
 * \brief Parent class for all parsers
 */
class Parser
{
public:
  bool fileExists(std::string file);  
  bool isSystemLittleEndian();

//  /**
//   * \brief Method to swap endianess
//   */
//  template <typename T>
//  static void swapEndian(T &val) {
//    union U {
//      T val;
//      std::array<std::unsigned int8_t, sizeof(T)> raw;
//    } src, dst;
//
//    src.val = val;
//    std::reverse_copy(src.raw.begin(), src.raw.end(), dst.raw.begin());
//    val = dst.val;
//  }

protected:
  void checkFile(std::string file);  
};

#endif // PARSER_H
