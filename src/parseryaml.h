#ifndef PARSERYAML_H
#define PARSERYAML_H

#include <vector>
#include <string>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <map>

#include <ryml_std.hpp>
#include <ryml.hpp>

#include "defines.h"
#include "dictionary.h"
#include "parser.h"


/** \brief Read/write input config file
 * TODO: better management of options with mandatory options,
 *       or a dependency tree and default values.
 */
class ParserYaml : public Parser
{
public:
  ParserYaml();
  
  bool readConfig(const std::string& fileName);
  Dictionary       getData();
  PtrU<Dictionary> stealData();

private:

  Dictionary readMain(const ryml::NodeRef& node);

  void readStringValues(const ryml::NodeRef& node, 
                        const std::vector<std::string>& keys,
                        Dictionary& dictionary);
  void readIntValues(   const ryml::NodeRef& node, 
                        const std::vector<std::string>& keys,
                        Dictionary& dictionary);
  void readDoubleValues(const ryml::NodeRef& node, 
                        const std::vector<std::string>& keys,
                        Dictionary& dictionary);
  void readBoolValues(  const ryml::NodeRef& node, 
                        const std::vector<std::string>& keys,
                        Dictionary& dictionary);
  Dictionary readState(const ryml::NodeRef& node);

  /// Buffer for parsed data
  PtrU<Dictionary> data_;

  // Temporary
  double dTmp_;
  int    iTmp_;
  bool   bTmp_;
  std::string sTmp_;
  std::vector<std::string> sVecTmp_;
};


#endif
