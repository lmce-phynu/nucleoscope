#include "parseryaml.h"

using namespace std;

//------------------------------------------------------------------------------
ParserYaml::ParserYaml(): Parser(),
  data_(new Dictionary)
{
}

//-----------------------------------------------------------------------------
bool ParserYaml::readConfig(const string& filename)
{
  // Read file
  std::ifstream t(filename);
  if (!t)
  {
    return false;
  }
  std::stringstream buffer;
  buffer << t.rdbuf();
  string contents = buffer.str();
  t.close();
  
  // Parse content to a tree
  ryml::csubstr s = ryml::to_csubstr(contents);
  ryml::Tree tree = ryml::parse_in_arena(s); 

  // Unserialize content into a dictionary
  ryml::NodeRef node = tree.rootref();
  *data_ = readMain(node);

  return true;
}


//-----------------------------------------------------------------------------
Dictionary ParserYaml::readMain(const ryml::NodeRef& node)
{
  Dictionary dictionary;
  vector<string> keys;

  // String
  keys = {"input",
          "output",
          "state_type"
        };
  readStringValues(node, keys, dictionary);

  // Integer
  keys = {"Z",
          "N",
          "seed",
          "n_sampling_loops"};
  readIntValues(node, keys, dictionary);

  // Double
  keys = {"n_batch",
          "batch_size",
          "burn_in_batches",
          "jump",
          "z_split",
          "spin_flip_rate",
          "step_width"};
  readDoubleValues(node, keys, dictionary);

  // Boolean
  keys = {"save_configurations",
          "save_densities",
          "force_start_from_scratch"
         };
  readBoolValues(node, keys, dictionary);

  // Dictionaries
  if (node.has_child("state"))
  {
    Dictionary d = readState(node["state"]);
    dictionary.setDict("state", d);
  }

  return dictionary;
}


//------------------------------------------------------------------------------
/**
 * Return the dictionary of data using a copy
 */
Dictionary ParserYaml::getData()
{
  return *data_;
}


//------------------------------------------------------------------------------
/**
 * Move the dictionary of data to the returned pointer without copy.
 * The remaining internal data_ Dictionary becomes empty.
 */
PtrU<Dictionary> ParserYaml::stealData()
{
  return std::move(data_);
}


//-----------------------------------------------------------------------------
/**
 * Read the values of type std::string for a list of keys and add it into
 * the dictionary.
 */
void ParserYaml::readStringValues(const ryml::NodeRef& node,
                                  const vector<string>& keys,
                                  Dictionary& dictionary)
{
  for (auto key : keys)
  { 
    ryml::csubstr treeKey = ryml::to_csubstr(key);
    if (node.has_child(treeKey))
    { 
      node[treeKey] >> sTmp_;
      dictionary.setStr(key, sTmp_);
    }
  }
}


//-----------------------------------------------------------------------------
/**
 * Read the values of type int for a list of keys and add it into
 * the dictionary.
 */
void ParserYaml::readIntValues(const ryml::NodeRef& node,
                               const vector<string>& keys,
                               Dictionary& dictionary)
{
  for (auto key : keys)
  { 
    ryml::csubstr treeKey = ryml::to_csubstr(key);
    if (node.has_child(treeKey))
    { 
      node[treeKey] >> iTmp_;
      dictionary.setInt(key, iTmp_);
    }
  }
}


//-----------------------------------------------------------------------------
/**
 * Read the values of type double for a list of keys and add it into
 * the dictionary.
 */
void ParserYaml::readDoubleValues(const ryml::NodeRef& node,
                               const vector<string>& keys,
                               Dictionary& dictionary)
{
  for (auto key : keys)
  { 
    ryml::csubstr treeKey = ryml::to_csubstr(key);
    if (node.has_child(treeKey))
    { 
      node[treeKey] >> dTmp_;
      dictionary.setDouble(key, dTmp_);
    }
  }
}


//-----------------------------------------------------------------------------
/**
 * Read the values of type bool for a list of keys and add it into
 * the dictionary.
 */
void ParserYaml::readBoolValues(const ryml::NodeRef& node,
                               const vector<string>& keys,
                               Dictionary& dictionary)
{
  for (auto key : keys)
  { 
    ryml::csubstr treeKey = ryml::to_csubstr(key);
    if (node.has_child(treeKey))
    { 
      node[treeKey] >> bTmp_;
      dictionary.setBool(key, bTmp_);
    }
  }
}


//-----------------------------------------------------------------------------
/**
 * Read the sub-dictionary containing options for the state
 */
Dictionary ParserYaml::readState(const ryml::NodeRef& node)
{
  Dictionary dictionary;
  vector<string> keys;

  // String
  keys = {"type", "interpolation"};
  readStringValues(node, keys, dictionary);

  string type = dictionary.getStr("type");
  if (type == "pbcs")
  {
    // Integer
    keys = {"n_gauge_angles"};
    readIntValues(node, keys, dictionary);

    // Double
    keys = {"basis_cutoff"};
    readDoubleValues(node, keys, dictionary);
  }

  return dictionary;
}
