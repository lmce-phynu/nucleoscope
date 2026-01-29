#ifndef DICTIONARY_H
#define DICTIONARY_H

#include<string>
#include<map>
#include<vector>
#include<iostream>
#include<stdexcept>

#include "defines.h"
#include "exceptions.h"

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** /brief Enumeration of possible types in a Dictionary
 *
 */
enum class ValueType {
  BOOL,
  INT,
  DOUBLE,
  STRING,
  INT_VEC,
  DOUBLE_VEC,
  STRING_VEC,
  DOUBLE_MAT,
  DICTIONARY,
  DICTIONARY_VEC,

};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Mother class for a container of different types of value
 * 
 */
class ValueContainer
{
  public:
    ValueContainer(ValueType t);
    virtual ~ValueContainer();
    ValueType getType();

  private:
    ValueType type_;
};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief A key/value container
 * 
 * This class implements a key/value container with multi-type storage.
 */
class Dictionary
{
public:
  Dictionary();
  Dictionary(const Dictionary& other);
  Dictionary& operator=(const Dictionary& other);
  ~Dictionary();
  
  PtrS<Dictionary> clone();
  
  bool hasInt(const std::string& key) const;
  bool hasBool(const std::string& key) const;
  bool hasIVec(const std::string& key) const;
  bool hasDouble(const std::string& key) const;
  bool hasDVec(const std::string& key) const;
  bool hasDMat(const std::string& key) const;
  bool hasStr(const std::string& key) const;
  bool hasSVec(const std::string& key) const;
  bool hasDict(const std::string& key) const;
  bool hasDictVec(const std::string& key) const;
    
  void setInt(const std::string& key, const int& value, bool overwrite=true);
  void setBool(const std::string& key, const bool& value, bool overwrite=true);
  void setDouble(const std::string& key, const double& value, bool overwrite=true);
  void setStr(const std::string& key, const std::string& value, bool overwrite=true);
  void setIVec(const std::string& key, const std::vector<int>& value, bool overwrite=true);
  void setDVec(const std::string& key, const std::vector<double>& value, bool overwrite=true);
  void setDMat(const std::string& key, const std::vector<std::vector<double> >& value, bool overwrite=true);
  void setSVec(const std::string& key, const std::vector<std::string>& value, bool overwrite=true);
  void setDict(const std::string& key, const Dictionary& value, bool overwrite=true);
  void setDictVec(const std::string& key, const std::vector<Dictionary>& value, bool overwrite=true);

  int                               getInt(const std::string& key) const;
  bool                              getBool(const std::string& key) const;
  std::vector<int>                  getIVec(const std::string& key) const;
  double                            getDouble(const std::string& key) const;
  std::vector<double>               getDVec(const std::string& key) const;
  std::vector<std::vector<double> > getDMat(const std::string& key) const;
  std::string                       getStr(const std::string& key) const;
  std::vector<std::string>          getSVec(const std::string& key) const;
  Dictionary                        getDict(const std::string& key) const;
  std::vector<Dictionary>           getDictVec(const std::string& key) const;

  // Deprecated ?
  std::vector<std::string>          getDVecKeys() const;
  std::vector<std::string>          getDoubleKeys() const;

private:
  std::map<std::string, PtrS<ValueContainer> > map_;
};


// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Container for an integer
 *
 */
class IntContainer: public ValueContainer
{
  public:
    IntContainer(const int& value);
    int getValue();

  private:
    int value_;
};


// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Container for a boolean
 *
 */
class BoolContainer: public ValueContainer
{
  public:
    BoolContainer(const bool& value);
    bool getValue();

  private:
    bool value_;
};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Container for a double
 *
 */
class DoubleContainer: public ValueContainer
{
  public:
    DoubleContainer(const double& value);
    double getValue();

  private:
    double value_;
};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Container for a string
 *
 */
class StringContainer: public ValueContainer
{
  public:
    StringContainer(const std::string& value);
    std::string getValue();

  private:
    std::string value_;
};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Container for a vector of integer
 *
 */
class IntVecContainer: public ValueContainer
{
  public:
    IntVecContainer(const std::vector<int>& value);
    std::vector<int> getValue();

  private:
    std::vector<int> value_;
};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Container for a vector of double
 *
 */
class DoubleVecContainer: public ValueContainer
{
  public:
    DoubleVecContainer(const std::vector<double>& value);
    std::vector<double> getValue();

  private:
    std::vector<double> value_;
};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Container for a vector of string
 *
 */
class StringVecContainer: public ValueContainer
{
  public:
    StringVecContainer(const std::vector<std::string>& value);
    std::vector<std::string> getValue();

  private:
    std::vector<std::string> value_;
};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Container for a vector of vector of double
 *
 */
class DoubleMatContainer: public ValueContainer
{
  public:
    DoubleMatContainer(const std::vector<std::vector<double> >& value);
    std::vector<std::vector<double> > getValue();

  private:
    std::vector<std::vector<double> > value_;
};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Container for a dictionary
 *
 */
class DictionaryContainer: public ValueContainer
{
  public:
    DictionaryContainer(const Dictionary& value);
    Dictionary getValue();

  private:
    Dictionary value_;
};

// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/** \brief Container for a dictionary
 *
 */
class DictionaryVecContainer: public ValueContainer
{
  public:
    DictionaryVecContainer(const std::vector<Dictionary>& value);
    std::vector<Dictionary> getValue();

  private:
    std::vector<Dictionary> value_;
};

#endif // DICTIONARY_H
