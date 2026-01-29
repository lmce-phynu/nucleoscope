#include "dictionary.h"

using namespace std;


// -----------------------------------------------------------------------------
Dictionary::Dictionary()
{

}


// -----------------------------------------------------------------------------
Dictionary::Dictionary(const Dictionary& other):
map_(other.map_)
{

}

// -----------------------------------------------------------------------------
Dictionary::~Dictionary()
{

}


// -----------------------------------------------------------------------------
Dictionary& Dictionary::operator=(const Dictionary& other)
{
  map_ = other.map_;
  return *this;
}

// -----------------------------------------------------------------------------
PtrS<Dictionary> Dictionary::clone()
{
  return PtrS<Dictionary>(new Dictionary(*this));
}


//-----------------------------------------------------------------------------
bool Dictionary::hasBool(const string& key) const{
    return map_.count(key) && map_.at(key)->getType() == ValueType::BOOL;
}


//-----------------------------------------------------------------------------
bool Dictionary::hasInt(const string& key) const
{
    return map_.count(key) && map_.at(key)->getType() == ValueType::INT;
}


//-----------------------------------------------------------------------------
bool Dictionary::hasIVec(const string& key) const
{
    return map_.count(key) && map_.at(key)->getType() == ValueType::INT_VEC;
}


//----------------------------------------------------------------------------- 
bool Dictionary::hasDouble(const string& key) const
{
    return map_.count(key) && map_.at(key)->getType() == ValueType::DOUBLE;
}


// -----------------------------------------------------------------------------
bool Dictionary::hasDVec(const string& key) const
{
    return map_.count(key) && map_.at(key)->getType() == ValueType::DOUBLE_VEC;
}


// -----------------------------------------------------------------------------
bool Dictionary::hasSVec(const string& key) const
{
    return map_.count(key) && map_.at(key)->getType() == ValueType::STRING_VEC;
}


// -----------------------------------------------------------------------------
bool Dictionary::hasDMat(const string& key) const
{
    return map_.count(key) && map_.at(key)->getType() == ValueType::DOUBLE_MAT;
}


// -----------------------------------------------------------------------------
bool Dictionary::hasStr(const string& key) const
{
    return map_.count(key) && map_.at(key)->getType() == ValueType::STRING;
}


// -----------------------------------------------------------------------------
bool Dictionary::hasDict(const string& key) const
{
    return map_.count(key) && map_.at(key)->getType() == ValueType::DICTIONARY;
}

// -----------------------------------------------------------------------------
bool Dictionary::hasDictVec(const string& key) const
{
    return map_.count(key) && map_.at(key)->getType() == ValueType::DICTIONARY_VEC;
}

// -----------------------------------------------------------------------------
/** 
 * Return the double associated to key if present in the dictionary.
 * Rise an exception otherwise.
 */
double Dictionary::getDouble(const string& key) const
{
  if ( !hasDouble(key) ) 
  {
    throw logic_error(errorMsg(__FILE__,__FUNCTION__,"No double value available for key: '"+ key+"'"));
  }
  PtrS<DoubleContainer> container = dynamic_pointer_cast<DoubleContainer>(map_.at(key));
  return container->getValue();
}


// -----------------------------------------------------------------------------
bool Dictionary::getBool(const string& key) const
{
  if ( !hasBool(key) ) 
  {
    throw logic_error(errorMsg(__FILE__,__FUNCTION__,"No bool value available for key: '"+ key+"'"));
  }
  PtrS<BoolContainer> container = dynamic_pointer_cast<BoolContainer>(map_.at(key));
  return container->getValue();
}


// -----------------------------------------------------------------------------
vector<double> Dictionary::getDVec(const string& key) const
{
  if ( !hasDVec(key) ) 
  {
    throw logic_error(errorMsg(__FILE__,__FUNCTION__,"No double vector value available for key: '"+ key+"'"));
  }
  PtrS<DoubleVecContainer> container = dynamic_pointer_cast<DoubleVecContainer>(map_.at(key));
  return container->getValue();
}


// -----------------------------------------------------------------------------
vector<vector<double> > Dictionary::getDMat(const string& key) const
{
  if ( !hasDMat(key) ) 
  {
    throw logic_error(errorMsg(__FILE__,__FUNCTION__,"No double matrix value available for key: '"+ key+"'"));
  }
  PtrS<DoubleMatContainer> container = dynamic_pointer_cast<DoubleMatContainer>(map_.at(key));
  return container->getValue();
}


// -----------------------------------------------------------------------------
int Dictionary::getInt(const string& key) const
{
  if ( !hasInt(key) )
  {
    throw logic_error(errorMsg(__FILE__,__FUNCTION__,"No integer value available for key: '"+ key+"'"));
  }
  PtrS<IntContainer> container = dynamic_pointer_cast<IntContainer>(map_.at(key));
  return container->getValue();
}


// -----------------------------------------------------------------------------
Dictionary Dictionary::getDict(const string& key) const
{
  if ( !hasDict(key) )
  {
    throw logic_error(errorMsg(__FILE__,__FUNCTION__,"No dictionary value available for key: '"+ key+"'"));
  }
  PtrS<DictionaryContainer> container = dynamic_pointer_cast<DictionaryContainer>(map_.at(key));
  return container->getValue();
}


// -----------------------------------------------------------------------------
vector<Dictionary> Dictionary::getDictVec(const string& key) const
{
  if ( !hasDictVec(key) )
  {
    throw logic_error(errorMsg(__FILE__,__FUNCTION__,"No dictionary value available for key: '"+ key+"'"));
  }
  PtrS<DictionaryVecContainer> container = dynamic_pointer_cast<DictionaryVecContainer>(map_.at(key));
  return container->getValue();
}

// -----------------------------------------------------------------------------
vector<int> Dictionary::getIVec(const string& key) const
{
  if ( !hasIVec(key) )
  {
    throw logic_error(errorMsg(__FILE__,__PRETTY_FUNCTION__,"No integer vector value available for key: '"+ key+"'"));
  }
  PtrS<IntVecContainer> container = dynamic_pointer_cast<IntVecContainer>(map_.at(key));
  return container->getValue();
}


// -----------------------------------------------------------------------------
string Dictionary::getStr(const string& key) const
{
  if ( !hasStr(key) )
  {
    throw logic_error(errorMsg(__FILE__,__FUNCTION__,"No string value available for key: '"+ key+"'"));
  }
  PtrS<StringContainer> container = dynamic_pointer_cast<StringContainer>(map_.at(key));
  return container->getValue();
}


// -----------------------------------------------------------------------------
vector<string> Dictionary::getSVec(const string& key) const
{
  if ( !hasSVec(key) )
  {
    throw logic_error(errorMsg(__FILE__,__FUNCTION__,"No string vector value available for key: '"+ key+"'"));
  }
  PtrS<StringVecContainer> container = dynamic_pointer_cast<StringVecContainer>(map_.at(key));
  return container->getValue();
}


// -----------------------------------------------------------------------------
void Dictionary::setBool(const string& key, const bool& value, bool overwrite)
{
  if (map_.count(key) && !overwrite)
  {
    cout<<"in Dictionary::setBool, key= "+key+" already exists, new value has not been set..."<<endl;
  }
  else
  {
    map_[key] = PtrS<ValueContainer>( new BoolContainer(value) );
  }
}


// -----------------------------------------------------------------------------
void Dictionary::setInt(const string& key, const int& value, bool overwrite)
{
  if(map_.count(key) && !overwrite)
  {
      cout<<"in "<<__FUNCTION__<<", key= "+key+" already exists, new value has not been set..."<<endl;
  }
  else
  {
    map_[key] = PtrS<ValueContainer>( new IntContainer(value) );
  }
}


// -----------------------------------------------------------------------------
void Dictionary::setDict(const string& key, const Dictionary& value, bool overwrite)
{
  if(map_.count(key) && !overwrite)
  {
      cout<<"in "<<__FUNCTION__<<", key= "+key+" already exists, new value has not been set..."<<endl;
  }
  else
  {
    map_[key] = PtrS<ValueContainer>( new DictionaryContainer(value) );
  }
}


// -----------------------------------------------------------------------------
void Dictionary::setDictVec(const string& key, const vector<Dictionary>& value, bool overwrite)
{
  if(map_.count(key) && !overwrite)
  {
      cout<<"in "<<__FUNCTION__<<", key= "+key+" already exists, new value has not been set..."<<endl;
  }
  else
  {
    map_[key] = PtrS<ValueContainer>( new DictionaryVecContainer(value) );
  }
}


// -----------------------------------------------------------------------------
/** 
 * Write the pair (key, double value) in the dictionary. If the overwrite flag is
 * false and a previous entry exists then the write will be ignored.
 */
void Dictionary::setDouble(const string& key, const double& value, bool overwrite)
{
  if(map_.count(key) && !overwrite)
  {
      cout<<"in "<<__FUNCTION__<<", key= "+key+" already exists, new value has not been set..."<<endl;
  }
  else
  {
    map_[key] = PtrS<ValueContainer>( new DoubleContainer(value) );
  }
}


// -----------------------------------------------------------------------------
void Dictionary::setStr(const string& key, const string& value, bool overwrite)
{
  if(map_.count(key) && !overwrite)
  {
      cout<<"in "<<__FUNCTION__<<", key= "+key+" already exists, new value has not been set..."<<endl;
  }
  else
  {
    map_[key] = PtrS<ValueContainer>( new StringContainer(value) );
  }
}


// -----------------------------------------------------------------------------
void Dictionary::setIVec(const string& key, const vector<int>& value, bool overwrite)
{
  if(map_.count(key) && !overwrite)
  {
      cout<<"in "<<__FUNCTION__<<", key= "+key+" already exists, new value has not been set..."<<endl;
  }
  else
  {
    map_[key] = PtrS<ValueContainer>( new IntVecContainer(value) );
  }
}


// -----------------------------------------------------------------------------
void Dictionary::setDVec(const string& key, const vector<double>& value, bool overwrite)
{
  if(map_.count(key) && !overwrite)
  {
      cout<<"in "<<__FUNCTION__<<", key= "+key+" already exists, new value has not been set..."<<endl;
  }
  else
  {
    map_[key] = PtrS<ValueContainer>( new DoubleVecContainer(value) );
  }
}


// -----------------------------------------------------------------------------
void Dictionary::setSVec(const string& key, const vector<string>& value, bool overwrite)
{
  if(map_.count(key) && !overwrite)
  {
      cout<<"in "<<__FUNCTION__<<", key= "+key+" already exists, new value has not been set..."<<endl;
  }
  else
  {
    map_[key] = PtrS<ValueContainer>( new StringVecContainer(value) );
  }
}


// -----------------------------------------------------------------------------
void Dictionary::setDMat(const string& key, const vector<vector<double> >& value, bool overwrite) 
{
  if(map_.count(key) && !overwrite)
  {
      cout<<"in "<<__FUNCTION__<<", key= "+key+" already exists, new value has not been set..."<<endl;
  }
  else
  {
    map_[key] = PtrS<ValueContainer>( new DoubleMatContainer(value) );
  }
}


// -----------------------------------------------------------------------------
vector< string > Dictionary::getDVecKeys() const
{
  vector<string> keys;
  for (auto it = map_.begin(); it!= map_.end(); it++)
  {
    if (it->second->getType() == ValueType::DOUBLE_VEC)
    {
      keys.push_back(it->first);
    }
  }
  return keys;
}


// -----------------------------------------------------------------------------
/**
 * Return the list of keys of the double map.
 */
vector< string > Dictionary::getDoubleKeys() const
{
  vector<string> keys;
  for (auto it = map_.begin(); it!= map_.end(); it++)
  {
    if (it->second->getType() == ValueType::DOUBLE)
    {
      keys.push_back(it->first);
    }
  }
  return keys;
}


// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------

// -----------------------------------------------------------------------------
ValueContainer::ValueContainer(ValueType t):
  type_(t)
{}

// -----------------------------------------------------------------------------
ValueContainer::~ValueContainer()
{}

// -----------------------------------------------------------------------------
ValueType ValueContainer::getType()
{
  return type_;
}

// -----------------------------------------------------------------------------
IntContainer::IntContainer(const int& value): 
  ValueContainer(ValueType::INT),
  value_(value)
{}

// -----------------------------------------------------------------------------
int IntContainer::getValue()
{
  return value_;
}

// -----------------------------------------------------------------------------
BoolContainer::BoolContainer(const bool& value): 
  ValueContainer(ValueType::BOOL),
  value_(value)
{}

// -----------------------------------------------------------------------------
bool BoolContainer::getValue()
{
  return value_;
}

// -----------------------------------------------------------------------------
DictionaryContainer::DictionaryContainer(const Dictionary& value): 
  ValueContainer(ValueType::DICTIONARY),
  value_(value)
{}

// -----------------------------------------------------------------------------
Dictionary DictionaryContainer::getValue()
{
  return value_;
}

// -----------------------------------------------------------------------------
DoubleContainer::DoubleContainer(const double& value): 
  ValueContainer(ValueType::DOUBLE),
  value_(value)
{}

// -----------------------------------------------------------------------------
double DoubleContainer::getValue()
{
  return value_;
}

// -----------------------------------------------------------------------------
StringContainer::StringContainer(const string& value): 
  ValueContainer(ValueType::STRING),
  value_(value)
{}

// -----------------------------------------------------------------------------
string StringContainer::getValue()
{
  return value_;
}

// -----------------------------------------------------------------------------
IntVecContainer::IntVecContainer(const vector<int>& value): 
  ValueContainer(ValueType::INT_VEC),
  value_(value)
{}

// -----------------------------------------------------------------------------
vector<int> IntVecContainer::getValue()
{
  return value_;
}

// -----------------------------------------------------------------------------
DoubleVecContainer::DoubleVecContainer(const vector<double>& value): 
  ValueContainer(ValueType::DOUBLE_VEC),
  value_(value)
{}

// -----------------------------------------------------------------------------
vector<double> DoubleVecContainer::getValue()
{
  return value_;
}

// -----------------------------------------------------------------------------
StringVecContainer::StringVecContainer(const vector<string>& value): 
  ValueContainer(ValueType::STRING_VEC),
  value_(value)
{}

// -----------------------------------------------------------------------------
vector<string> StringVecContainer::getValue()
{
  return value_;
}

// -----------------------------------------------------------------------------
DoubleMatContainer::DoubleMatContainer(const vector<vector<double> >& value): 
  ValueContainer(ValueType::DOUBLE_MAT),
  value_(value)
{}

// -----------------------------------------------------------------------------
vector<vector<double> > DoubleMatContainer::getValue()
{
  return value_;
}

// -----------------------------------------------------------------------------
DictionaryVecContainer::DictionaryVecContainer(const vector<Dictionary>& value): 
  ValueContainer(ValueType::DICTIONARY_VEC),
  value_(value)
{}

// -----------------------------------------------------------------------------
vector<Dictionary> DictionaryVecContainer::getValue()
{
  return value_;
}
