#include "strtools.h"

using namespace std;

//------------------------------------------------------------------------------
/** /brief Split a string with some delimiter
 *
 */
vector< string > strtools::split(const string & str, char delim) 
{
  string strBis = removeEndSpaces(str);
  vector<string> res;
  string word;
  istringstream stream(strBis);
  
  while(getline(stream, word, delim))
  {
    res.push_back(word);
  }
  
  return res;
}

//------------------------------------------------------------------------------
/** /brief Split a string with some delimiter
 *
 * Delimiter is the space, and this method merges multiple delimiters.
 */
vector< string > strtools::split(const string & str) 
 {
   string strBis = removeEndSpaces(str);
   int nbrSep = std::count(strBis.begin(), strBis.end(), ' ');
   vector<string> res;
   res.reserve(nbrSep + 1);
   string word;
   istringstream stream(strBis);
   
  stream>>word;
  while(!stream.eof())
  {
    res.push_back(word);
    stream>>word;
  }
  res.push_back(word);
   
   return res;
 }


//------------------------------------------------------------------------------
/** /brief Parse a string so it can be given as argv in main()
 * 
 */
char** strtools::strToArgv(int & myArgc, const string & str){
  vector<string> words= split(str);
  myArgc= words.size();
  char ** arr = new char*[words.size()];
  for(size_t i = 0; i < words.size(); i++){
    arr[i] = new char[words[i].size() + 1];
    strcpy(arr[i], words[i].c_str());
  }
  
  return arr;
}


//------------------------------------------------------------------------------
/** /brief Parse a string so it can be given as argv in main()
 * 
 */
vector< string > strtools::argToStr(int& myArgc, char** myArgv)
{
  vector<string> res(myArgc);
  for(int i=0; i<myArgc; i++){
    string word(myArgv[i]);
    res[i]= word;
  }
  return res;
}


//------------------------------------------------------------------------------
/**
 * 
 */
string strtools::removeEndSpaces(const string &s)
{
  int last = s.size() - 1;
  while (last >= 0 && s[last] == ' ')
    --last;
  return s.substr(0, last + 1);
}


//------------------------------------------------------------------------------
void strtools::splitPath(string path, string& dir, string& file)
{
  unsigned int found = path.find_last_of("/\\");
  if (found == (unsigned int) string::npos)
  {
    dir = "";
    file = path;
  }
  else
  {
    dir = path.substr(0, found);
    file = path.substr(found+1);
  }
}


//------------------------------------------------------------------------------
bool strtools::endsWith(const std::string& str, const std::string& suffix)
{
  return str.size() >= suffix.size() && 0 == str.compare(str.size()-suffix.size(), suffix.size(), suffix);
}

//------------------------------------------------------------------------------
string strtools::isoTypeToStr(const IsoType& type)
{
  string res = "";
  if (type == IsoType::NEUTRON)
  {
    res = "n";
  }
  else if (type == IsoType::PROTON)
  {
    res = "p";
  }
  else if (type == IsoType::ISOSCALAR)
  {
    res = "t";
  }
  else if (type == IsoType::ISOVECTOR)
  {
    res = "v";
  }
  return res;
}

