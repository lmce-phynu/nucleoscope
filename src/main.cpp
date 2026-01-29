#include <filesystem>

#include "dictionary.h"
#include "parseryaml.h"
#include "masterloop.h"

int main( int argc, char *argv[] ) 
{
  if( argc != 2 )
  {
    std::cout<<"Usage: "<<argv[0]<<" input_file.yml"<<std::endl;
    return 0.;
  }

  // Read user input
  ParserYaml parser;
  parser.readConfig(argv[1]);
  Dictionary config = parser.getData();
  if (!config.hasBool("force_start_from_scratch"))
  {
    config.setBool("force_start_from_scratch", false);
  }

  // Manage output directory
  std::string outputDir = config.getStr("output");
  if (std::filesystem::exists(outputDir) && !config.getBool("force_start_from_scratch"))
  {
    std::cout<<"Restart calculation from existing output"<<std::endl;
    config.setBool("restart", true);
    std::filesystem::create_directory(outputDir);
  }
  else
  {
    std::cout<<"Start calculation from scratch"<<std::endl;
    config.setBool("restart", false);
    std::filesystem::remove_all(outputDir);
    std::filesystem::create_directory(outputDir);
  }

  // Run a series of sampling loops
  MasterLoop loop(config);
  loop.initialize();
  loop.run();

  return 0.;
}
