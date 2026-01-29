#ifndef TESTUTILS_H
#define TESTUTILS_H

#include <string>

#include "config.h"

//------------------------------------------------------------------------------
/**
 * Home path
 */
static const std::string projectPath = PROJECT_HOME ;

//------------------------------------------------------------------------------
/**
 * Tests inputs path
 */
static const std::string testInputsPath = projectPath + "/tests/inputs";

//------------------------------------------------------------------------------
/**
 * Tests inputs path
 */
static const std::string testOutputsPath = projectPath + "/tests/outputs";

//------------------------------------------------------------------------------
/**
* Return true if output files must be cleaned
*/
bool cleanFiles(void);

#endif
