//                                               -*- C++ -*-
/**
 *  @brief ResourceMap defines top-most resourceMap strategies
 *
 *  Copyright 2005-2027 Airbus-EDF-IMACS-ONERA-Phimeca
 *
 *  This library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with this library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#include <mutex>
#include <thread>
#include "openturns/OTconfig.hxx"
#include "openturns/OSS.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Path.hxx"
#include "openturns/Collection.hxx"
#include "openturns/XMLToolbox.hxx"

#ifdef OPENTURNS_HAVE_LIBXML2
#include <libxml/tree.h>
#endif

BEGIN_NAMESPACE_OPENTURNS

static const char * ConfigurationFileName = "openturns.conf";
#if defined OPENTURNS_HAVE_LIBXML2
static const char * RootElementName = "openturns-configuration";
static const char * XMLTag_value_str              = "value_str";
static const char * XMLTag_value_float            = "value_float";
static const char * XMLTag_value_int              = "value_int";
static const char * XMLTag_value_bool             = "value_bool";
#endif

static std::mutex ResourceMap_InstanceMutex_;
static ResourceMap * ResourceMap_P_instance_ = nullptr;
static const ResourceMap_init static_initializer_ResourceMap;

ResourceMap_init::ResourceMap_init()
{
  static std::once_flag flag;
  std::call_once(flag, [&]()
  {
    ResourceMap_P_instance_ = new ResourceMap;
  });
}

ResourceMap_init::~ResourceMap_init()
{
  static std::once_flag flag;
  std::call_once(flag, [&]()
  {
    delete ResourceMap_P_instance_;
    ResourceMap_P_instance_ = nullptr;
  });
}


template<>
MutexLockSingleton<ResourceMap>::MutexLockSingleton(ResourceMap & singleton)
  : singleton_(singleton)
  , lock_(ResourceMap_InstanceMutex_) {}


/* GetInstance gives a locked access to the singleton */
MutexLockSingleton<ResourceMap> ResourceMap::GetInstance()
{
  static const ResourceMap_init force_instantiation;
  // ResourceMap_InstanceMutex_ is always initialized
  return *ResourceMap_P_instance_;
}

/* Get the list of keys */
std::vector<String> ResourceMap::GetKeys()
{
  return GetInstance().lock().getKeys();
}

std::vector<String> ResourceMap::GetStringKeys()
{
  return GetInstance().lock().getStringKeys();
}

std::vector<String> ResourceMap::GetScalarKeys()
{
  return GetInstance().lock().getScalarKeys();
}

std::vector<String> ResourceMap::GetUnsignedIntegerKeys()
{
  return GetInstance().lock().getUnsignedIntegerKeys();
}

std::vector<String> ResourceMap::GetBoolKeys()
{
  return GetInstance().lock().getBoolKeys();
}

std::vector<String> ResourceMap::GetStringEnum(const String & key)
{
  return GetInstance().lock().getStringEnum(key);
}

/* Get a value in the map */
String ResourceMap::GetType(const String & key)
{
  return GetInstance().lock().getType(key);
}

/* Get a value in the map */
String ResourceMap::Get(const String & key)
{
  return GetInstance().lock().get(key);
}

String ResourceMap::GetAsString(const String & key)
{
  return GetInstance().lock().getAsString(key);
}

Bool ResourceMap::GetAsBool(const String & key)
{
  return GetInstance().lock().getAsBool( key);
}

UnsignedInteger ResourceMap::GetAsUnsignedInteger(const String & key)
{
  return GetInstance().lock().getAsUnsignedInteger(key);
}

Scalar ResourceMap::GetAsScalar(const String & key)
{
  return GetInstance().lock().getAsScalar(key);
}

UnsignedInteger ResourceMap::GetSize()
{
  return GetInstance().lock().getSize();
}

UnsignedInteger ResourceMap::GetStringSize()
{
  return GetInstance().lock().getStringSize();
}

UnsignedInteger ResourceMap::GetScalarSize()
{
  return GetInstance().lock().getScalarSize();
}

UnsignedInteger ResourceMap::GetUnsignedIntegerSize()
{
  return GetInstance().lock().getUnsignedIntegerSize();
}

UnsignedInteger ResourceMap::GetBoolSize()
{
  return GetInstance().lock().getBoolSize();
}

/* Set a value in the map */
void ResourceMap::Set(const String & key, const String & value)
{
  GetInstance().lock().set(key, value);
}

void ResourceMap::SetAsString(const String & key, const String & value)
{
  GetInstance().lock().setAsString(key, value);
}

void ResourceMap::SetAsBool(const String & key, const Bool value)
{
  GetInstance().lock().setAsBool(key, value);
}

void ResourceMap::SetAsUnsignedInteger(const String & key, const UnsignedInteger value)
{
  GetInstance().lock().setAsUnsignedInteger(key, value);
}

void ResourceMap::SetAsScalar(const String & key, const Scalar value)
{
  GetInstance().lock().setAsScalar(key, value);
}

void ResourceMap::AddAsString(const String & key, const String & value, const std::vector<String> & enumValues)
{
  GetInstance().lock().addAsString(key, value, enumValues);
}

void ResourceMap::AddAsBool(const String & key, const Bool value)
{
  GetInstance().lock().addAsBool(key, value);
}

void ResourceMap::AddAsUnsignedInteger(const String & key, const UnsignedInteger value)
{
  GetInstance().lock().addAsUnsignedInteger(key, value);
}

void ResourceMap::AddAsScalar(const String & key, const Scalar value)
{
  GetInstance().lock().addAsScalar(key, value);
}

Bool ResourceMap::HasKey(const String & key)
{
  return GetInstance().lock().hasKey(key);
}

Bool ResourceMap::HasStringEnum(const String & key)
{
  return GetInstance().lock().hasStringEnum(key);
}

void ResourceMap::Reset()
{
  GetInstance().lock().reset();
}

void ResourceMap::RemoveKey(const String & key)
{
  GetInstance().lock().removeKey(key);
}

std::vector<String> ResourceMap::FindKeys(const String & substr)
{
  return GetInstance().lock().findKeys(substr);
}

/* Default constructor */
ResourceMap::ResourceMap()
{
  reset();
}

/* Method for retrieving information from the resource map */
String ResourceMap::getType(const String & key) const
{
  // First, try to retrieve the value from the String map
  {
    Collection<String> keys;
    for (MapStringType::const_iterator it = mapString_.begin(); it != mapString_.end(); ++it)
    {
      keys.add(it->first);
    }
    const MapStringType::const_iterator it = mapString_.find(key);
    if (it != mapString_.end()) return "str";
  }
  // Second, try to retrieve the value from the Scalar map
  {
    Collection<String> keys;
    for (MapScalarType::const_iterator it = mapScalar_.begin(); it != mapScalar_.end(); ++it)
    {
      keys.add(it->first);
    }
    const MapScalarType::const_iterator it = mapScalar_.find(key);
    if (it != mapScalar_.end()) return "float";
  }
  // Third, try to retrieve the value from the UnsignedInteger map
  {
    Collection<String> keys;
    for (MapUnsignedIntegerType::const_iterator it = mapUnsignedInteger_.begin(); it != mapUnsignedInteger_.end(); ++it)
    {
      keys.add(it->first);
    }
    const MapUnsignedIntegerType::const_iterator it = mapUnsignedInteger_.find(key);
    if (it != mapUnsignedInteger_.end()) return "int";
  }
  // Fourth, try to retrieve the value from the Bool map
  {
    Collection<String> keys;
    for (MapBoolType::const_iterator it = mapBool_.begin(); it != mapBool_.end(); ++it)
    {
      keys.add(it->first);
    }
    const MapBoolType::const_iterator it = mapBool_.find(key);
    if (it != mapBool_.end()) return "bool";
  }
  throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap.";
}

String ResourceMap::get(const String & key) const
{
  // First, try to retrieve the value from the String map
  {
    const MapStringType::const_iterator it = mapString_.find(key);
    if (it != mapString_.end()) return it->second;
  }
  // Second, try to retrieve the value from the Scalar map
  {
    const MapScalarType::const_iterator it = mapScalar_.find(key);
    if (it != mapScalar_.end()) return (OSS() << it->second);
  }
  // Third, try to retrieve the value from the UnsignedInteger map
  {
    const MapUnsignedIntegerType::const_iterator it = mapUnsignedInteger_.find(key);
    if (it != mapUnsignedInteger_.end()) return (OSS() << it->second);
  }
  // Fourth, try to retrieve the value from the Bool map
  {
    const MapBoolType::const_iterator it = mapBool_.find(key);
    if (it != mapBool_.end()) return (OSS() << it->second);
  }
  throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap.";
}

Bool ResourceMap::hasKey(const String & key) const
{
  return ((mapString_.find(key) != mapString_.end())
          || (mapScalar_.find(key) != mapScalar_.end())
          || (mapUnsignedInteger_.find(key) != mapUnsignedInteger_.end())
          || (mapBool_.find(key) != mapBool_.end()));
}

Bool ResourceMap::hasStringEnum(const String & key) const
{
  return mapStringEnum_.find(key) != mapStringEnum_.end();
}

void ResourceMap::removeKey(const String & key)
{
  if (!hasKey(key))
    throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap";

  const String keyType(getType(key));
  if (keyType == "str")
  {
    mapString_.erase(mapString_.find(key));
    if (mapStringEnum_.find(key) != mapStringEnum_.end())
      mapStringEnum_.erase(mapStringEnum_.find(key));
  }
  else if (keyType == "float")
    mapScalar_.erase(mapScalar_.find(key));
  else if (keyType == "int")
    mapUnsignedInteger_.erase(mapUnsignedInteger_.find(key));
  else if (keyType == "bool")
    mapBool_.erase(mapBool_.find(key));
}

String ResourceMap::getAsString(const String & key) const
{
  const MapStringType::const_iterator it = mapString_.find(key);
  if (it != mapString_.end()) return it->second;
  throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap as a String.";
}

Scalar ResourceMap::getAsScalar(const String & key) const
{
  const MapScalarType::const_iterator it = mapScalar_.find(key);
  if (it != mapScalar_.end()) return it->second;
  throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap as a Scalar.";
}

UnsignedInteger ResourceMap::getAsUnsignedInteger(const String & key) const
{
  const MapUnsignedIntegerType::const_iterator it = mapUnsignedInteger_.find(key);
  if (it != mapUnsignedInteger_.end()) return it->second;
  throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap as an UnsignedInteger.";
}

Bool ResourceMap::getAsBool(const String & key) const
{
  const MapBoolType::const_iterator it = mapBool_.find(key);
  if (it != mapBool_.end()) return it->second;
  throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap as a Bool.";
}

/* Get the size of the map */
UnsignedInteger ResourceMap::getSize() const
{
  return getStringSize() + getScalarSize() + getUnsignedIntegerSize() + getBoolSize();
}

UnsignedInteger ResourceMap::getStringSize() const
{
  return mapString_.size();
}

UnsignedInteger ResourceMap::getScalarSize() const
{
  return mapScalar_.size();
}

UnsignedInteger ResourceMap::getUnsignedIntegerSize() const
{
  return mapUnsignedInteger_.size();
}

UnsignedInteger ResourceMap::getBoolSize() const
{
  return mapBool_.size();
}

/* Method for setting information into the resource map */
void ResourceMap::set(const String & key, const String & value)
{
  // First, check if the given key is already defined in one of the maps
  // to convert it to the correct type
  // First, try to retrieve the value from the String map
  {
    const MapStringType::iterator it = mapString_.find(key);
    if (it != mapString_.end())
    {
      it->second = value;
      return;
    }
  }
  // Second, try to retrieve the value from the Scalar map
  {
    const MapScalarType::iterator it = mapScalar_.find(key);
    if (it != mapScalar_.end())
    {
      Scalar scalarValue = -1.0;
      std::istringstream iss(value);
      iss >> scalarValue;
      it->second = scalarValue;
      return;
    }
  }
  // Third, try to retrieve the value from the UnsignedInteger map
  {
    const MapUnsignedIntegerType::iterator it = mapUnsignedInteger_.find(key);
    if (it != mapUnsignedInteger_.end())
    {
      UnsignedInteger unsignedIntegerValue = 0;
      std::istringstream iss(value);
      iss >> unsignedIntegerValue;
      it->second = unsignedIntegerValue;
      return;
    }
  }
  // Fourth, try to retrieve the value from the Bool map
  {
    const MapBoolType::iterator it = mapBool_.find(key);
    if (it != mapBool_.end())
    {
      Bool boolValue = false;
      // First, try to recover the bool value from the "true" or "false" strings
      if (value == "true") boolValue = true;
      else if (value == "false") boolValue = false;
      // Second, try to recover the bool from the literal value
      else
      {
        std::istringstream iss(value);
        iss >> boolValue;
      }
      it->second = boolValue;
      return;
    }
  }
  throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap.";
}

void ResourceMap::setAsString(const String & key, const String & value)
{
  const MapStringType::iterator it = mapString_.find(key);
  if (it == mapString_.end())
    throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap as a String.";
  const MapStringEnumType::iterator it2 = mapStringEnum_.find(key);
  if (it2 != mapStringEnum_.end() && std::find(it2->second.begin(), it2->second.end(), value) == it2->second.end())
  {
    String possibleValues;
    for (std::vector<String>::iterator it3 = it2->second.begin(); it3 != it2->second.end(); ++ it3)
      possibleValues += *it3 + ", ";
    throw InvalidArgumentException(HERE) << "Value for key '" << key << "' must be one of: " << possibleValues << " got '" << value << "'";
  }
  it->second = value;
}

void ResourceMap::setAsBool(const String & key, const Bool value)
{
  const MapBoolType::iterator it = mapBool_.find(key);
  if (it == mapBool_.end())
    throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap as a Bool.";
  it->second = value;
}

void ResourceMap::setAsUnsignedInteger(const String & key, const UnsignedInteger value)
{
  MapUnsignedIntegerType::iterator it = mapUnsignedInteger_.find(key);
  if (it == mapUnsignedInteger_.end())
    throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap as an UnsignedInteger.";
  it->second = value;
}

void ResourceMap::setAsScalar(const String & key, const Scalar value)
{
  MapScalarType::iterator it = mapScalar_.find(key);
  if (it == mapScalar_.end())
    throw InternalException(HERE) << "Key '" << key << "' is missing in ResourceMap as a Scalar.";
  it->second = value;
}

void ResourceMap::addAsString(const String & key, const String & value, const std::vector<String> & enumValues)
{
  if (mapString_.find(key) != mapString_.end())
    throw InternalException(HERE) << "Key '" << key << "' is already in ResourceMap as a String.";
  if (enumValues.size())
  {
    if (std::find(enumValues.begin(), enumValues.end(), value) == enumValues.end())
      throw InternalException(HERE) << "Enum values do not contain value '" <<  value << "'";
    mapStringEnum_[key] = enumValues;
  }
  mapString_[key] = value;
}

void ResourceMap::addAsBool(const String & key, const Bool value)
{
  if (mapBool_.find(key) != mapBool_.end())
    throw InternalException(HERE) << "Key '" << key << "' is already in ResourceMap as a Bool.";
  mapBool_[key] = value;
}

void ResourceMap::addAsUnsignedInteger(const String & key, const UnsignedInteger value)
{
  if (mapUnsignedInteger_.find(key) != mapUnsignedInteger_.end())
    throw InternalException(HERE) << "Key '" << key << "' is already in ResourceMap as an UnsignedInteger.";
  mapUnsignedInteger_[key] = value;
}

void ResourceMap::addAsScalar(const String & key, const Scalar value)
{
  if (mapScalar_.find(key) != mapScalar_.end())
    throw InternalException(HERE) << "Key '" << key << "' is already in ResourceMap as a Scalar.";
  mapScalar_[key] = value;
}

/* Update the ResourceMap with information from the configuration file */
void ResourceMap::readConfigurationFile(const FileName & configurationFile)
{
#if defined OPENTURNS_HAVE_LIBXML2
  LOGINFO(OSS() << "Using configuration file " << configurationFile);

  // Open the configuration file and load it in a DOM document for later analysis
  XMLDoc document(configurationFile);

  // Check it is an OpenTURNS' one
  const xmlNodePtr rootElt = xmlDocGetRootElement(document);
  if (rootElt == NULL) throw ConfigurationFileParsingException(HERE) << "Wrapper file has no root element" << configurationFile;
  if (xmlStrcmp(rootElt->name, reinterpret_cast<const xmlChar *>(RootElementName)))
    throw ConfigurationFileParsingException(HERE) << "Wrapper file " << configurationFile
        << " has an invalid root element (" << rootElt->name << ")"
        << " at line " << xmlGetLineNo(rootElt);


  // Walk through the DOM document to read the data
  if (rootElt && rootElt->children)
  {
    for (xmlNodePtr current = rootElt->children; current; current = current->next)
    {
      if (XML::IsElement(current))
      {
        const String key = XML::ToString(current->name);
        // Try to get a String value
        {
          const String value = XML::GetAttributeByName(current, XMLTag_value_str);
          if (value.size() > 0)
          {
            mapString_[key] = value;
            continue;
          }
        } // String
        // Try to get a Scalar value
        {
          const String value = XML::GetAttributeByName(current, XMLTag_value_float);
          if (value.size() > 0)
          {
            Scalar scalarValue = -1.0;
            std::istringstream iss(value);
            iss >> scalarValue;
            mapScalar_[key] = scalarValue;
            continue;
          }
        } // Scalar
        // Try to get an UnsignedInteger value
        {
          const String value = XML::GetAttributeByName(current, XMLTag_value_int);
          if (value.size() > 0)
          {
            UnsignedInteger unsignedIntegerValue = 0;
            std::istringstream iss(value);
            iss >> unsignedIntegerValue;
            mapUnsignedInteger_[key] = unsignedIntegerValue;
            continue;
          }
        } // UnsignedInteger
        // Try to get a Bool value
        {
          const String value = XML::GetAttributeByName( current, XMLTag_value_bool);
          if (value.size() > 0)
          {
            Bool boolValue = false;
            // First, try to recover the bool value from the "true" or "false" strings
            if (value == "true") boolValue = true;
            else if (value == "false") boolValue = false;
            // Second, try to recover the bool from the literal value
            else
            {
              std::istringstream iss(value);
              iss >> boolValue;
            }
            mapBool_[key] = boolValue;
            continue;
          }
        } // Bool
      } // if XML::IsElement
    } // for xmlNodePtr
  } // if root
#else
  (void)configurationFile;
#endif
}


/* Find the configuration file in specific path (see Path class for algorithm) */
FileName ResourceMap::findConfigurationFile() const
{
  Path::DirectoryList dirList = Path::GetConfigDirectoryList();
  return Path::FindFileByNameInDirectoryList(ConfigurationFileName, dirList);
}

/* Load the configuration file */
void ResourceMap::loadConfigurationFile()
{
  try
  {
    readConfigurationFile(findConfigurationFile());
  }
  catch (const FileNotFoundException &)
  {
    LOGWARN(OSS() << "The configuration file has not been found, using default parameters.");
  }
}

/* Load the configuration defined at installation time */
void ResourceMap::loadDefaultConfiguration()
{
  // using physical cores numbers (logical/2) is faster in most situations
  addAsUnsignedInteger("TBB-ThreadsNumber", std::max(std::thread::hardware_concurrency() / 2, 1u));
  if (const char* env_num_threads = std::getenv("OPENTURNS_NUM_THREADS"))
  {
    try
    {
      setAsUnsignedInteger("TBB-ThreadsNumber", std::stoi(env_num_threads));
    }
    catch (const std::invalid_argument &)
    {
      throw InternalException(HERE) << "OPENTURNS_NUM_THREADS must be an integer, got " << env_num_threads;
    }
  }
  addAsUnsignedInteger("Cache-MaxSize", 65536);

  // Os parameters
  addAsBool("Os-RemoveFiles", true);

  // XMLStorageManager parameters
  addAsUnsignedInteger("XMLStorageManager-DefaultCompressionLevel", 0);

  // Collection parameters
  addAsUnsignedInteger("Collection-size-visible-in-str-from", 10);

  // SpecFunc parameters
  addAsScalar("SpecFunc-Precision", 2.0e-16);
  addAsUnsignedInteger("SpecFunc-MaximumIteration", 1000);
  addAsScalar("SpecFunc-LauricellaTolerance", 1.0e-14);
  addAsUnsignedInteger("SpecFunc-LauricellaMaximumDegree", 1024);

  // SymbolicParser parameters
  addAsString("SymbolicParser-Backend", SYMBOLICPARSER_DEFAULT_BACKEND);

  // SymbolicParserExprTk parameters
  addAsUnsignedInteger("SymbolicParserExprTk-SmallSize", 100);
  addAsUnsignedInteger("SymbolicParserExprTk-MaxStackDepth", 400);
  addAsUnsignedInteger("SymbolicParserExprTk-MaxNodeDepth", 10000);
  addAsBool("SymbolicParserExprTk-DisableCommutativeCheck", true);

  // SymbolicParserMuParser parameters
  addAsUnsignedInteger("SymbolicParserMuParser-SmallSize", 1000);

  // DesignProxy parameters
  addAsUnsignedInteger("DesignProxy-DefaultCacheSize", 16777216);// 2^24=16777216=128 Mio

  // KDTree parameters
  addAsUnsignedInteger("KDTree-leaf_max_size", 10);
  addAsUnsignedInteger("KDTree-n_thread_build", getAsUnsignedInteger("TBB-ThreadsNumber"));

  // KFold parameters
  addAsUnsignedInteger("KFold-DefaultK", 10);

  // KFold parameters
  addAsBool("KFoldSplitter-Randomize", false);

  // BlendedStep parameters //
  addAsScalar("BlendedStep-DefaultEta", 1.0);

  // CenteredFiniteDifferenceGradient parameters //
  addAsScalar("CenteredFiniteDifferenceGradient-DefaultEpsilon", 1.0e-5);

  // CenteredFiniteDifferenceHessian parameters //
  addAsScalar("CenteredFiniteDifferenceHessian-DefaultEpsilon", 1.0e-4);

  // NonCenteredFiniteDifferenceGradient parameters //
  addAsScalar("NonCenteredFiniteDifferenceGradient-DefaultEpsilon", 1.0e-7);

  // PiecewiseHermiteEvaluation parameters //
  addAsScalar("PiecewiseHermiteEvaluation-EpsilonRegular", 1.0e-12);
  addAsBool("PiecewiseHermiteEvaluation-DefaultEnableExtrapolation", true);

  // PiecewiseLinearEvaluation parameters //
  addAsScalar("PiecewiseLinearEvaluation-EpsilonRegular", 1.0e-12);
  addAsBool("PiecewiseLinearEvaluation-DefaultEnableExtrapolation", true);

  // UniVariatePolynomialImplementation parameters //
  addAsUnsignedInteger("UniVariatePolynomial-SmallDegree", 400);

  // Pie parameters //
  addAsScalar("Pie-HorizontalMargin", 0.3);
  addAsScalar("Pie-VerticalMargin", 0.1);
  addAsScalar("Pie-SmallValue", 1.0e-4);
  addAsUnsignedInteger("Pie-LabelEllipsisSize", 20);

  // DrawableImplementation parameters //
  addAsScalar("Drawable-DefaultLineWidth", 1.0);
  addAsString("Drawable-AlternativePattern", "S");
  addAsString("Drawable-DefaultFillStyle", "solid");
  addAsString("Drawable-DefaultLineStyle", "solid");
  addAsString("Drawable-DefaultPaletteName", "Tableau");
  addAsString("Drawable-DefaultPattern", "s");
  addAsString("Drawable-DefaultPointStyle", "plus");
  addAsUnsignedInteger("Drawable-DefaultPalettePhase", 12);

  // Text drawable
  addAsScalar("Text-DefaultTextSize", 0.75);

  // GraphImplementation parameters //
  addAsScalar("Graph-DefaultHorizontalMargin", 0.05);
  addAsScalar("Graph-DefaultLegendFontSize", 10.0);
  addAsScalar("Graph-DefaultVerticalMargin", 0.05);

  // Contour parameters //
  addAsUnsignedInteger("Contour-DefaultLevelsNumber", 10);
  addAsBool("Contour-DefaultIsFilled", false);
  addAsBool("Contour-DefaultDrawLabels", true);
  addAsString("Contour-DefaultColorMapNorm", "linear", {"asinh", "linear", "log", "logit", "symlog", "rank"});
  addAsString("Contour-DefaultColorMap", "viridis");
  addAsString("Contour-DefaultColorBarPosition", "right");
  addAsString("Contour-DefaultExtend", "both");
  addAsScalar("Contour-DefaultAlpha", 1.0);

  // Cross cuts parameters
  addAsBool("CrossCuts-DefaultWithMonoDimensionalCuts", true);

  // IntervalMesher parameters //
  addAsBool("IntervalMesher-UseDiamond", false);

  // LevelSetMesher parameters //
  addAsBool("LevelSetMesher-SolveEquation", true);
  addAsBool("LevelSetMesher-UseQEF", false);
  addAsUnsignedInteger("LevelSetMesher-MaxRefinementLevels", 0);

  // PointToPointEvaluation parameters //
  addAsUnsignedInteger("PointToPointEvaluation-BlockSize", 256);

  // FieldToPointConnection parameters //
  addAsUnsignedInteger("FieldToPointConnection-BlockSize", 256);

  // FieldFunctionalChaosAlgorithm
  addAsBool("FieldFunctionalChaosAlgorithm-DefaultRecompress", false);

  // FieldToPointFunctionalChaosAlgorithm
  addAsString("FieldToPointFunctionalChaosAlgorithm-CopulaType", "Normal", {"Normal", "Beta"});

  // PointToFieldFunctionalChaosAlgorithm
  addAsString("PointToFieldFunctionalChaosAlgorithm-Expansion", "LeastSquaresExpansion", {"LeastSquaresExpansion", "FunctionalChaosAlgorithm"});

  // SQP parameters //
  addAsScalar("SQP-DefaultOmega", 1.0e-4);
  addAsScalar("SQP-DefaultSmooth", 1.2);
  addAsScalar("SQP-DefaultTau", 0.5);

  // TNC parameters //
  addAsScalar("TNC-DefaultAccuracy", 1.0e-4);
  addAsScalar("TNC-DefaultEta", 0.25);
  addAsScalar("TNC-DefaultFmin", 1.0);
  addAsScalar("TNC-DefaultRescale", 1.3);
  addAsScalar("TNC-DefaultStepmx", 10.0);
  addAsUnsignedInteger("TNC-DefaultMaxCGit", 50);

  // AbdoRackwitz parameters //
  addAsScalar("AbdoRackwitz-DefaultOmega", 1.0e-4);
  addAsScalar("AbdoRackwitz-DefaultSmooth", 1.2);
  addAsScalar("AbdoRackwitz-DefaultTau", 0.5);

  // MultiStart parameters //
  addAsBool("MultiStart-KeepResults", true);

  // NLopt parameters
  addAsUnsignedInteger("NLopt-InitialSeed", 0);

  // OptimizationAlgorithm parameters //
  addAsScalar("OptimizationAlgorithm-DefaultMaximumAbsoluteError", 1.0e-5);
  addAsScalar("OptimizationAlgorithm-DefaultMaximumConstraintError", 1.0e-5);
  addAsScalar("OptimizationAlgorithm-DefaultMaximumRelativeError", 1.0e-5);
  addAsScalar("OptimizationAlgorithm-DefaultMaximumResidualError", 1.0e-5);
  addAsScalar("OptimizationAlgorithm-DefaultMaximumTimeDuration", -1.0);
  addAsUnsignedInteger("OptimizationAlgorithm-DefaultMaximumCallsNumber", 1000);
  addAsUnsignedInteger("OptimizationAlgorithm-DefaultMaximumIterationNumber", 100);
  addAsBool("OptimizationAlgorithm-DefaultCheckStatus", true);

  // SCIP parameters //
  addAsUnsignedInteger("SCIP-DefaultMaximumCallsNumber", 1000000);
  addAsUnsignedInteger("SCIP-DefaultMaximumIterationNumber", 10000);

  // Pagmo parameters //
  addAsUnsignedInteger("Pagmo-InitialSeed", 0);
  addAsString("Pagmo-UnconstrainMethod", "death penalty");
  addAsBool("Pagmo-memory", false);
  addAsBool("Pagmo-DefaultIncrementalEvolution", false);
  // gaco
  addAsUnsignedInteger("Pagmo-gaco-ker", 63);
  addAsScalar("Pagmo-gaco-q", 1.0);
  addAsScalar("Pagmo-gaco-oracle", 0.0);
  addAsScalar("Pagmo-gaco-acc", 0.01);
  addAsUnsignedInteger("Pagmo-gaco-threshold", 1);
  addAsUnsignedInteger("Pagmo-gaco-n_gen_mark", 7);
  addAsUnsignedInteger("Pagmo-gaco-impstop", 100000);
  addAsScalar("Pagmo-gaco-focus", 0.0);
  // de
  addAsScalar("Pagmo-de-F", 0.8);
  addAsScalar("Pagmo-de-CR", 0.9);
  addAsUnsignedInteger("Pagmo-de-variant", 2);
  addAsUnsignedInteger("Pagmo-sade-variant", 2);
  addAsUnsignedInteger("Pagmo-sade-variant_adptv", 1);
  addAsUnsignedInteger("Pagmo-de1220-variant_adptv", 1);
  // ihs
  addAsScalar("Pagmo-ihs-phmcr", 0.85);
  addAsScalar("Pagmo-ihs-ppar_min", 0.35);
  addAsScalar("Pagmo-ihs-ppar_max", 0.99);
  addAsScalar("Pagmo-ihs-bw_min", 1e-5);
  addAsScalar("Pagmo-ihs-bw_max", 1.0);
  // pso
  addAsScalar("Pagmo-pso-omega", 0.7298);
  addAsScalar("Pagmo-pso-eta1", 2.05);
  addAsScalar("Pagmo-pso-eta2", 2.05);
  addAsScalar("Pagmo-pso-max_vel", 0.5);
  addAsUnsignedInteger("Pagmo-pso-variant", 5);
  addAsUnsignedInteger("Pagmo-pso-neighb_type", 2);
  addAsUnsignedInteger("Pagmo-pso-neighb_param", 4);
  // sga
  addAsScalar("Pagmo-sga-cr", 0.9);
  addAsScalar("Pagmo-sga-eta_c", 1.0);
  addAsScalar("Pagmo-sga-m", 0.01);
  addAsScalar("Pagmo-sga-param_m", 1.0);
  addAsUnsignedInteger("Pagmo-sga-param_s", 2);
  addAsString("Pagmo-sga-crossover", "exponential");
  addAsString("Pagmo-sga-mutation", "polynomial");
  addAsString("Pagmo-sga-selection", "tournament");
  // simulated_annealing
  addAsScalar("Pagmo-simulated_annealing-Ts", 10.0);
  addAsScalar("Pagmo-simulated_annealing-Tf", 0.1);
  addAsUnsignedInteger("Pagmo-simulated_annealing-n_T_adj", 10);
  addAsUnsignedInteger("Pagmo-simulated_annealing-n_range_adj", 1);
  addAsUnsignedInteger("Pagmo-simulated_annealing-bin_size", 20);
  addAsScalar("Pagmo-simulated_annealing-start_range", 1.0);
  // bee_colony
  addAsUnsignedInteger("Pagmo-bee_colony-limit", 20);
  // cmaes
  addAsScalar("Pagmo-cmaes-cc", -1.0);
  addAsScalar("Pagmo-cmaes-cs", -1.0);
  addAsScalar("Pagmo-cmaes-c1", -1.0);
  addAsScalar("Pagmo-cmaes-cmu", -1.0);
  addAsScalar("Pagmo-cmaes-sigma0", 0.5);
  // xnes
  addAsScalar("Pagmo-xnes-eta_mu", -1.0);
  addAsScalar("Pagmo-xnes-eta_sigma", -1.0);
  addAsScalar("Pagmo-xnes-eta_b", -1.0);
  addAsScalar("Pagmo-xnes-sigma0", -1.0);
  // nsga2
  addAsScalar("Pagmo-nsga2-cr", 0.95);
  addAsScalar("Pagmo-nsga2-eta_c", 10.0);
  addAsScalar("Pagmo-nsga2-m", 0.01);
  addAsScalar("Pagmo-nsga2-eta_m", 50.0);
  // nsga3
  addAsScalar("Pagmo-nsga3-cr", 1.0);
  addAsScalar("Pagmo-nsga3-eta_c", 30.0);
  addAsScalar("Pagmo-nsga3-mut", 0.1);
  addAsScalar("Pagmo-nsga3-eta_mut", 20.0);
  addAsUnsignedInteger("Pagmo-nsga3-divisions", 12);
  addAsUnsignedInteger("Pagmo-nsga3-divisions_inner", 0);
  addAsBool("Pagmo-nsga3-random_mating", true);
  // moead
  addAsString("Pagmo-moead-weight_generation", "grid");
  addAsString("Pagmo-moead-decomposition", "tchebycheff");
  addAsUnsignedInteger("Pagmo-moead-neighbours", 20);
  addAsScalar("Pagmo-moead-CR", 1.0);
  addAsScalar("Pagmo-moead-F", 0.5);
  addAsScalar("Pagmo-moead-eta_m", 20.0);
  addAsScalar("Pagmo-moead-realb", 0.9);
  addAsUnsignedInteger("Pagmo-moead-limit", 2);
  addAsBool("Pagmo-moead-preserve_diversity", true);
  // mhaco
  addAsUnsignedInteger("Pagmo-mhaco-ker", 63);
  addAsScalar("Pagmo-mhaco-q", 1.0);
  addAsUnsignedInteger("Pagmo-mhaco-threshold", 1);
  addAsUnsignedInteger("Pagmo-mhaco-n_gen_mark", 7);
  addAsScalar("Pagmo-mhaco-focus", 0.0);
  // nspso
  addAsScalar("Pagmo-nspso-omega", 0.6);
  addAsScalar("Pagmo-nspso-c1", 2.0);
  addAsScalar("Pagmo-nspso-c2", 2.0);
  addAsScalar("Pagmo-nspso-chi", 1.0);
  addAsScalar("Pagmo-nspso-v_coeff", 0.5);
  addAsUnsignedInteger("Pagmo-nspso-leader_selection_range", 60);
  addAsString("Pagmo-nspso-diversity_mechanism", "crowding distance");

  // Dlib optimization parameters //
  addAsScalar("Dlib-DefaultInitialTrustRegionRadius", 1.0);
  addAsScalar("Dlib-DefaultWolfeRho", 0.01);
  addAsScalar("Dlib-DefaultWolfeSigma", 0.9);
  addAsUnsignedInteger("Dlib-DefaultMaxLineSearchIterations", 100);
  addAsUnsignedInteger("Dlib-InitialSeed", 0);

  // EfficientGlobalOptimization parameters //
  addAsScalar("EfficientGlobalOptimization-DefaultAEITradeoff", 1.0);
  addAsScalar("EfficientGlobalOptimization-DefaultCorrelationLengthFactor", 1.0);
  addAsUnsignedInteger("EfficientGlobalOptimization-DefaultMultiStartExperimentSize", 100);
  addAsUnsignedInteger("EfficientGlobalOptimization-DefaultMultiStartNumber", 20);
  addAsUnsignedInteger("EfficientGlobalOptimization-DefaultParameterEstimationPeriod", 1);
  addAsString("EfficientGlobalOptimization-DefaultOptimizationAlgorithm", "Cobyla");

  // LOLAVoronoi parameters //
  addAsScalar("LOLAVoronoi-HybridScoreTradeoff", 0.5);
  addAsBool("LOLAVoronoi-UseTruncatedDistribution", false);
  addAsUnsignedInteger("LOLAVoronoi-MaximumCombinationsNumber", 100);
  addAsUnsignedInteger("LOLAVoronoi-DefaultNeighbourhoodCandidatesNumber", 15);
  addAsUnsignedInteger("LOLAVoronoi-DefaultVoronoiMinimumSamplingSize", 1000);
  addAsUnsignedInteger("LOLAVoronoi-DefaultVoronoiMeanSamplingSize", 10);
  addAsString("LOLAVoronoi-DecompositionMethod", "Cholesky", {"SVD", "Cholesky", "QR"});
  addAsString("LOLAVoronoi-NonLinearityAggregationMethod", "Maximum", {"Maximum", "Average"});

  // Cobyla parameters //
  addAsScalar("Cobyla-DefaultRhoBeg", 0.1);

  // SolverImplementation parameters //
  addAsScalar("Solver-DefaultAbsoluteError",  1.0e-5);
  addAsScalar("Solver-DefaultRelativeError",  1.0e-5);
  addAsScalar("Solver-DefaultResidualError",  0.0   );
  addAsUnsignedInteger("Solver-DefaultMaximumFunctionEvaluation", 100);

  // CubaIntegration parameters //
  addAsScalar("CubaIntegration-DefaultMaximumAbsoluteError", 1.0e-4);
  addAsScalar("CubaIntegration-DefaultMaximumRelativeError", 1.0e-4);
  addAsScalar("CubaIntegration-divonne-border", 0.0);
  addAsScalar("CubaIntegration-divonne-maxchisq", 10.0);
  addAsScalar("CubaIntegration-divonne-mindeviation", 0.25);
  addAsScalar("CubaIntegration-suave-flatness", 25.0);
  addAsUnsignedInteger("CubaIntegration-DefaultMaximumCallsNumber", 1000000);
  addAsUnsignedInteger("CubaIntegration-mineval", 0);
  addAsUnsignedInteger("CubaIntegration-seed", 0);
  addAsUnsignedInteger("CubaIntegration-cuhre-key", 0);
  addAsUnsignedInteger("CubaIntegration-flags", 0);
  addAsUnsignedInteger("CubaIntegration-divonne-key1", 47);
  addAsUnsignedInteger("CubaIntegration-divonne-key2", 1);
  addAsUnsignedInteger("CubaIntegration-divonne-key3", 1);
  addAsUnsignedInteger("CubaIntegration-divonne-maxpass", 5);
  addAsUnsignedInteger("CubaIntegration-divonne-ngiven", 0);
  addAsUnsignedInteger("CubaIntegration-divonne-nextra", 0);
  addAsUnsignedInteger("CubaIntegration-suave-nnew", 1000);
  addAsUnsignedInteger("CubaIntegration-suave-nmin", 2);
  addAsUnsignedInteger("CubaIntegration-vegas-nstart", 1000);
  addAsUnsignedInteger("CubaIntegration-vegas-nincrease", 500);
  addAsUnsignedInteger("CubaIntegration-vegas-nbatch", 1000);
  addAsUnsignedInteger("CubaIntegration-vegas-gridno", 0);

  // CuhreIntegration parameters //
  addAsScalar("CuhreIntegration-DefaultMaximumAbsoluteError", 1.0e-4);
  addAsScalar("CuhreIntegration-DefaultMaximumRelativeError", 1.0e-4);
  addAsUnsignedInteger("CuhreIntegration-DefaultMaximumCallsNumber", 1000000);
  addAsUnsignedInteger("CuhreIntegration-mineval", 0);
  addAsUnsignedInteger("CuhreIntegration-key", 0);
  addAsUnsignedInteger("CuhreIntegration-flags", 0);

  // GaussKronrod parameters //
  addAsScalar("GaussKronrod-MaximumError",  1.0e-12);
  addAsUnsignedInteger("GaussKronrod-MaximumSubIntervals", 100);

  // GaussLegendre parameters //
  addAsUnsignedInteger("GaussLegendre-DefaultMarginalIntegrationPointsNumber", 64);

  // FastHermite parameters //
  addAsUnsignedInteger("FastHermite-AsymptoticThreshold", 256);

  // FastJacobi parameters //
  addAsUnsignedInteger("FastJacobi-AsymptoticThreshold", 100);

  // FastLaguerre parameters //
  addAsUnsignedInteger("FastLaguerre-IterativeThreshold", 8);

  // FejerExperiment parameters //
  addAsUnsignedInteger("FejerExperiment-DefaultMarginalNodesNumber", 64);

  // NestedQuadrature parameters //
  addAsScalar("NestedQuadrature-MaximumError", 1.0e-7);
  addAsString("NestedQuadrature-Rule", "G3K7");
  addAsUnsignedInteger("NestedQuadrature-MaximumSubIntervals", 32);

  // Fehlberg parameters //
  addAsScalar("Fehlberg-InitialStep", 1.0e-7);
  addAsScalar("Fehlberg-LocalPrecision", 1.0e-10);
  addAsScalar("Fehlberg-MinimalStep", 1.0e-7);
  addAsUnsignedInteger("Fehlberg-DefaultOrder", 4);

  // KarhunenLoeveQuadratureAlgorithm parameters //
  addAsScalar("KarhunenLoeveQuadratureAlgorithm-RegularizationFactor", 0.0);

  // KarhunenLoeveSVDAlgorithm parameters //
  addAsBool("KarhunenLoeveSVDAlgorithm-UseRandomSVD", false);
  addAsString("KarhunenLoeveSVDAlgorithm-RandomSVDVariant", "Halko2010");
  addAsUnsignedInteger("KarhunenLoeveSVDAlgorithm-Halko2011Margin", 2);
  addAsUnsignedInteger("KarhunenLoeveSVDAlgorithm-Halko2011Iterations", 2);
  addAsUnsignedInteger("KarhunenLoeveSVDAlgorithm-RandomSVDMaximumRank", 1000);

  // KarhunenLoeveP1Algorithm parameters //
  addAsScalar("KarhunenLoeveP1Algorithm-RegularizationFactor", 0.0);
  addAsString("KarhunenLoeveP1Algorithm-CovarianceMatrixStorage", "DENSE", {"DENSE", "HMAT", "HODLR"});
  addAsString("KarhunenLoeveP1Algorithm-EigenvaluesSolver", "LAPACK");

  // AdaptiveStieltjesAlgorithm parameters //
  addAsScalar("AdaptiveStieltjesAlgorithm-MaximumError",  1.0e-12);
  addAsUnsignedInteger("AdaptiveStieltjesAlgorithm-MaximumSubIntervalsBetweenRoots", 64);

  // BasisOrthonormalizationAlgorithm parameters //
  addAsUnsignedInteger("BasisOrthonormalizationAlgorithm-DefaultDiscretization", 128);
  addAsUnsignedInteger("BasisOrthonormalizationAlgorithm-MaximumTensorNodes", 1000000);
  addAsScalar("BasisOrthonormalizationAlgorithm-Epsilon", 1.0e-11);

  // GaussLPQuadrature parameters //
  addAsUnsignedInteger("GaussLPQuadrature-AlphaS", 100);
  addAsUnsignedInteger("GaussLPQuadrature-Margin", 10);
  addAsUnsignedInteger("GaussLPQuadrature-Ngauss", 100);
  addAsUnsignedInteger("GaussLPQuadrature-MaximumTensorNodes", 1000000);
  addAsScalar("GaussLPQuadrature-Epsilon", 1.0e-5);
  addAsBool("GaussLPQuadrature-ClusterPath", true);
  addAsScalar("GaussLPQuadrature-MaximumAbsoluteError", 1.0e-12);
  addAsScalar("GaussLPQuadrature-MaximumRelativeError", 1.0e-12);
  addAsScalar("GaussLPQuadrature-MaximumObjectiveError", 1.0e-12);
  addAsScalar("GaussLPQuadrature-MaximumConstraintError", 1.0e-12);
  addAsString("GaussLPQuadrature-Solver", "choose");
  addAsString("GaussLPQuadrature-FallbackSolver", "ipm");

  // LinearModelTest parameters //
  addAsScalar("LinearModelTest-DefaultHarrisonMcCabeBreakpoint", 0.5);
  addAsScalar("LinearModelTest-DefaultLevel", 0.05);
  addAsString("LinearModelTest-DefaultDurbinWatsonHypothesis", "Equal");
  addAsUnsignedInteger("LinearModelTest-DefaultHarrisonMcCabeSimulationSize", 1000);

  // Last parameters //
  addAsUnsignedInteger("Last-DefaultMaximumSize", 65536);

  // Compact parameters //
  addAsUnsignedInteger("Compact-DefaultHalfMaximumSize", 1024);

  // CorrelationAnalysis parameters //
  addAsUnsignedInteger("CorrelationAnalysis-DimensionThresholdForLMGAndPMVDParallelization", 12);
  addAsUnsignedInteger("CorrelationAnalysis-MaximumInputDimensionForLMGAndPMVD", 28);

  // FaureSequence parameters //
  addAsUnsignedInteger("FaureSequence-InitialSeed", 1);

  // HaltonSequence parameters //
  addAsString("HaltonSequence-Scrambling", "NONE", {"NONE", "REVERSE", "RANDOM"});
  addAsUnsignedInteger("HaltonSequence-InitialSeed", 1);

  // HaselgroveSequence parameters //
  addAsUnsignedInteger("HaselgroveSequence-InitialSeed", 1);

  // LowDiscrepancySequence parameters //
  addAsUnsignedInteger("LowDiscrepancySequence-ScramblingSeed", 0);

  // ReverseHaltonSequence parameters //
  addAsUnsignedInteger("ReverseHaltonSequence-InitialSeed", 1);

  // SobolSequence parameters //
  addAsString("SobolSequence-Scrambling", "NONE", {"NONE", "MULTIDIGIT"});
  addAsUnsignedInteger("SobolSequence-InitialSeed", 1);
  addAsUnsignedInteger("SobolSequence-MultidigitBits", 31);
  addAsUnsignedInteger("SobolSequence-MultidigitMultiplier", 16807);

  // SobolIndicesExperiment parameters //
  addAsString("SobolIndicesExperiment-SamplingMethod", "MonteCarlo");

  // SobolIndicesAlgorithm parameters //
  addAsBool("SobolIndicesAlgorithm-DefaultUseAsymptoticDistribution", false);
  addAsScalar("SobolIndicesAlgorithm-DefaultBootstrapConfidenceLevel", 0.95);
  addAsUnsignedInteger("SobolIndicesAlgorithm-DefaultBlockSize", 1);
  addAsUnsignedInteger("SobolIndicesAlgorithm-DefaultBootstrapSize", 100);

  // RatioOfUniforms //
  addAsString("RatioOfUniforms-OptimizationAlgorithm", "Cobyla");
  addAsUnsignedInteger("RatioOfUniforms-CandidateNumber", 8192);
  addAsUnsignedInteger("RatioOfUniforms-MaximumMultiStart", 16);
  addAsUnsignedInteger("RatioOfUniforms-NormalizationSampleSize", 10000);

  // RankSobolSensitivityALgorithm//
  addAsScalar("RankSobolSensitivityAlgorithm-DefaultBootstrapSampleRatio", 0.8);

  // FAST parameters //
  addAsUnsignedInteger("FAST-DefaultInterferenceFactor", 4);
  addAsUnsignedInteger("FAST-DefaultResamplingSize", 1);

  // HSIC parameters //
  addAsBool("HSICEstimator-ParallelPValues", true);
  addAsUnsignedInteger("HSICEstimator-PermutationSize", 100);

  // RandomGenerator parameters //
  addAsUnsignedInteger("RandomGenerator-InitialSeed", 0);

  // CovarianceModelImplementation parameters //
  addAsScalar("CovarianceModel-DefaultNuggetFactor", 1e-12);
  addAsScalar("CovarianceModel-DefaultTMax",  5.0);
  addAsScalar("CovarianceModel-DefaultTMin", -5.0);
  addAsUnsignedInteger("CovarianceModel-DefaultPointNumber",  129);

  // DiracCovarianceModel parameters //
  addAsBool("DiracCovarianceModel-CheckUnique", true);

  // SpectralModel parameters //
  addAsScalar("SpectralModel-DefaultMaximumFrequency",  5.0);
  addAsScalar("SpectralModel-DefaultMinimumFrequency", -5.0);
  addAsUnsignedInteger("SpectralModel-DefaultFrequencyNumber",  129);

  // FieldImplementation parameters //
  addAsBool("Field-AutomaticScaling", true);
  addAsScalar("Field-ArrowRatio", 0.01);
  addAsScalar("Field-ArrowScaling", 1.0);
  addAsUnsignedInteger("Field-LevelNumber", 10);

  // SampleImplementation parameters
  addAsString("Sample-CSVFileSeparator", ";");
  addAsUnsignedInteger("Sample-CSVPrecision", 16);
  addAsString("Sample-CSVFormat", "scientific", {"scientific", "fixed", "defaultfloat"});
  addAsString("Sample-CommentMarker", "#");
  addAsUnsignedInteger("Sample-PrintEllipsisSize", 3);
  addAsUnsignedInteger("Sample-PrintEllipsisThreshold", 1000);
  addAsString("Sample-PrintFormat", "{:.7g}");
  addAsUnsignedInteger("Sample-SmallKendallTau", 23);

  // DomainImplementation parameters
  addAsScalar("Domain-SmallVolume",   1.0e-12);
  addAsString("Domain-DefaultInColor", "prettyOrange");
  addAsString("Domain-DefaultOutColor", "prettyBlue");

  // Mesh parameters
  addAsBool("Mesh-BackfaceCulling", false);
  addAsBool("Mesh-CheckValidity", false);
  addAsUnsignedInteger("Mesh-GridThreshold", 1024);
  addAsScalar("Mesh-AmbientFactor", 0.1);
  addAsScalar("Mesh-DiffuseFactor", 0.7);
  addAsScalar("Mesh-Shininess", 100.0);
  addAsScalar("Mesh-SpecularFactor", 0.2);
  addAsScalar("Mesh-VertexEpsilon", 1.0e-6);
  addAsScalar("Mesh-WeldEpsilon", 1.0e-12);
  addAsScalar("Mesh-DefaultThetaX", 0.3);
  addAsScalar("Mesh-DefaultThetaY", 0.3);
  addAsScalar("Mesh-DefaultThetaZ", 0.3);
  addAsString("Mesh-AmbientColor", "white");
  addAsString("Mesh-EdgeColor", "#FF7F0E88");
  addAsString("Mesh-FaceColor", "#1F77B488");
  addAsString("Mesh-LightColor", "white");
  addAsUnsignedInteger("Mesh-LargeSize", 5000);

  // BoundingVolumeHierarchy parameters
  addAsString("BoundingVolumeHierarchy-Strategy", "Mean");
  addAsUnsignedInteger("BoundingVolumeHierarchy-BinNumber", 50);

  // EnclosingSimplexAlgorithm parameters
  addAsScalar("EnclosingSimplexAlgorithm-BarycentricCoordinatesEpsilon", 1.0e-12);
  addAsUnsignedInteger("EnclosingSimplexAlgorithm-LargeDimension", 5);

  // Matrix parameters
  addAsUnsignedInteger("Matrix-size-visible-in-str-from", 5);
  addAsScalar("Matrix-DefaultSmallPivot", 1.0e-7);
  addAsScalar("Matrix-LargestEigenValueRelativeError", 1.0e-4);
  addAsScalar("Matrix-SymmetryThreshold", 1.0e-12);
  addAsUnsignedInteger("Matrix-LargestEigenValueIterations", 50);
  addAsScalar("Matrix-MaximalScaling", 1.0e-5);
  addAsScalar("Matrix-StartingScaling", 1.0e-13);

  // Tensor parameters
  addAsUnsignedInteger("Tensor-size-visible-in-str-from", 5);

  // Tensor parameters
  addAsUnsignedInteger("ComplexTensor-size-visible-in-str-from", 6);

  // BernsteinCopulaFactory parameters //
  addAsScalar("BernsteinCopulaFactory-alpha", 1.0);
  addAsString("BernsteinCopulaFactory-BinNumberSelectionMethod", "LogLikelihood", {"AMISE", "LogLikelihood", "PenalizedCsiszarDivergence"});
  addAsUnsignedInteger("BernsteinCopulaFactory-kFraction", 2);
  addAsUnsignedInteger("BernsteinCopulaFactory-MaxM", 1);
  addAsUnsignedInteger("BernsteinCopulaFactory-MinM", 2);
  addAsUnsignedInteger("BernsteinCopulaFactory-SamplingSize", 10000);

  // BurrFactory parameters //
  addAsScalar("BurrFactory-AbsolutePrecision", 1.0e-12);
  addAsScalar("BurrFactory-RelativePrecision", 1.0e-12);
  addAsScalar("BurrFactory-ResidualPrecision", 1.0e-12);
  addAsUnsignedInteger("BurrFactory-MaximumIteration", 10);

  // CompoundDistribution parameters //
  addAsUnsignedInteger("CompoundDistribution-MarginalIntegrationNodesNumber", 48);
  addAsUnsignedInteger("CompoundDistribution-MaximumIntegrationNodesNumber", 100000);
  addAsString("CompoundDistribution-ContinuousDiscretizationMethod", "GaussProduct", {"GaussProduct", "QMC", "MC"});

  // PointConditionalDistribution parameters //
  addAsBool("PointConditionalDistribution-InitializeSampling", true);
  addAsBool("PointConditionalDistribution-InitializeTransformation", true);
  addAsBool("PointConditionalDistribution-UseSimplifiedVersion", true);
  addAsBool("PointConditionalDistribution-UseGenericConditionalMethods", true);
  addAsBool("PointConditionalDistribution-UseFullParameters", false);
  addAsString("PointConditionalDistribution-OptimizationAlgorithm", "Cobyla");
  addAsString("PointConditionalDistribution-RangeAdaptationMethod", "NormalCopula", {"None", "Normal", "NormalCopula"});
  addAsUnsignedInteger("PointConditionalDistribution-RatioUniformCandidateNumber", 10000);
  addAsUnsignedInteger("PointConditionalDistribution-SmallDimension", 6);

  // PosteriorDistribution parameters //
  addAsString("PosteriorDistribution-OptimizationAlgorithm", "Cobyla");
  addAsUnsignedInteger("PosteriorDistribution-RatioUniformCandidateNumber", 10000);

  // ChristoffelDistribution parameters //
  addAsString("ChristoffelDistribution-OptimizationAlgorithm", "TNC");
  addAsUnsignedInteger("ChristoffelDistribution-RatioUniformCandidateNumber", 10000);
  addAsUnsignedInteger("ChristoffelDistribution-RatioUniformMaxDimension", 5);
  addAsUnsignedInteger("ChristoffelDistribution-KnSamplingSize", 100000);
  addAsBool("ChristoffelDistribution-ExactKn", true);
  addAsUnsignedInteger("ChristoffelDistribution-KnMaximumMultiStart", 16);
  addAsScalar("ChristoffelDistribution-KnSafetyFactor", 1.1);
  addAsUnsignedInteger("ChristoffelDistribution-SliceGridSize", 1000);

  // ChristoffelSubsampleExperiment parameters //
  addAsScalar("ChristoffelSubsampleExperiment-FrameTolerance", 0.5);
  addAsBool("ChristoffelSubsampleExperiment-Certified", false);
  addAsScalar("ChristoffelSubsampleExperiment-Gamma", 9.242343873386666);
  addAsUnsignedInteger("ChristoffelSubsampleExperiment-MaxAttempts", 10);
  addAsUnsignedInteger("ChristoffelSubsampleExperiment-MaxProjectionAttempts", 1000000);

  // CumulativeDistributionNetwork parameters //
  addAsUnsignedInteger("CumulativeDistributionNetwork-MaximumTerms", 1000000);

  // CompositeDistribution parameters //
  addAsScalar("CompositeDistribution-SolverEpsilon", 1.0e-14);
  addAsUnsignedInteger("CompositeDistribution-StepNumber", 256);

  // Dirichlet parameters //
  addAsUnsignedInteger("Dirichlet-DefaultIntegrationSize", 50);
  addAsUnsignedInteger("Dirichlet-CDFMaximumBoxDimension", 7);
  addAsUnsignedInteger("Dirichlet-CDFMaximumQuadratureDimension", 10);
  addAsUnsignedInteger("Dirichlet-CDFMaximumIntegerBeta", 128);
  addAsUnsignedInteger("Dirichlet-CDFMaximumTensorNodes", 20000000);
  addAsScalar("Dirichlet-CDFBoxTolerance", 1.0e-10);
  addAsScalar("Dirichlet-CDFExtonMaximumCancellation", 1.0e4);
  addAsScalar("Dirichlet-CDFUpperMaximumCancellation", 1.0e13);
  addAsScalar("Dirichlet-CDFNormalMinimumTotal", 1.0e5);
  addAsScalar("Dirichlet-CDFNormalMinimumShape", 100.0);
  addAsScalar("Dirichlet-CDFNormalMinimumProbability", 1.0e-12);

  // DirichletFactory parameters //
  addAsScalar("DirichletFactory-ParametersEpsilon", 1.0e-12);
  addAsUnsignedInteger("DirichletFactory-MaximumIteration", 10);

  // DiscreteCompoundDistribution parameters //
  addAsScalar("DiscreteCompoundDistribution-DefaultEpsilon", 1.0e-12);
  addAsUnsignedInteger("DiscreteCompoundDistribution-MaximumSize", 1048576);

  // ExtremeValueCopula parameters //
  addAsBool("ExtremeValueCopula-CheckPickandFunction", true);
  addAsUnsignedInteger("ExtremeValueCopula-CheckGridSize", 11);

  // FisherSnedecorFactory parameters //
  addAsScalar("FisherSnedecorFactory-D1LowerBound", 1.0e-2);
  addAsScalar("FisherSnedecorFactory-D2LowerBound", 1.0e-2);

  // FrechetFactory parameters //
  addAsScalar("FrechetFactory-BoundMargin", 10.0);

  // GeneralizedExtremeValue parameters //
  addAsScalar("GeneralizedExtremeValue-XiThreshold", 1.0e-6);
  addAsScalar("GeneralizedExtremeValue-MMin", 1.05);
  addAsScalar("GeneralizedExtremeValue-MMax", 1.0e3);

  // GeneralizedExtremeValueFactory parameters //
  addAsUnsignedInteger("GeneralizedExtremeValueFactory-MaximumCallsNumber", 10000);
  addAsScalar("GeneralizedExtremeValueFactory-MaximumAbsoluteError", 1.0e-5);
  addAsScalar("GeneralizedExtremeValueFactory-MaximumConstraintError", 1.0e-5);
  addAsScalar("GeneralizedExtremeValueFactory-MaximumObjectiveError", 1.0e-5);
  addAsScalar("GeneralizedExtremeValueFactory-MaximumRelativeError", 1.0e-5);
  addAsString("GeneralizedExtremeValueFactory-InitializationMethod", "Gumbel", {"Gumbel", "Static"});
  addAsString("GeneralizedExtremeValueFactory-NormalizationMethod", "MinMax", {"CenterReduce", "MinMax", "None"});
  addAsString("GeneralizedExtremeValueFactory-DefaultOptimizationAlgorithm", "Cobyla");

  // ProfileLikelihoodResult parameters //
  addAsScalar("ProfileLikelihoodResult-AbsolutePrecision", 1.0e-10);
  addAsScalar("ProfileLikelihoodResult-RelativePrecision", 1.0e-10);
  addAsScalar("ProfileLikelihoodResult-ConfidenceIntervalMargin", 0.05);
  addAsScalar("ProfileLikelihoodResult-TextMargin", 0.03);
  addAsScalar("ProfileLikelihoodResult-StartingScaling", 1e-2);

  // GeneralizedPareto parameters //
  addAsScalar("GeneralizedPareto-MMin", 1.05);
  addAsScalar("GeneralizedPareto-MMax", 1.0e3);

  // GeneralizedParetoFactory parameters //
  addAsScalar("GeneralizedParetoFactory-MaximumAbsoluteError", 1.0e-10);
  addAsScalar("GeneralizedParetoFactory-MaximumConstraintError", 1.0e-10);
  addAsScalar("GeneralizedParetoFactory-MaximumObjectiveError", 1.0e-10);
  addAsScalar("GeneralizedParetoFactory-MaximumRelativeError", 1.0e-10);
  addAsScalar("GeneralizedParetoFactory-MeanResidualLifeConfidenceLevel", 0.95);
  addAsScalar("GeneralizedParetoFactory-ThresholdStabilityConfidenceLevel", 0.95);
  addAsUnsignedInteger("GeneralizedParetoFactory-MaximumCallsNumber", 1000);
  addAsUnsignedInteger("GeneralizedParetoFactory-MeanResidualLifePointNumber", 100);
  addAsUnsignedInteger("GeneralizedParetoFactory-ThresholdStabilityPointNumber", 100);
  addAsUnsignedInteger("GeneralizedParetoFactory-SmallSize", 20);
  addAsString("GeneralizedParetoFactory-InitializationMethod", "Generic", {"Generic", "Static"});
  addAsString("GeneralizedParetoFactory-NormalizationMethod", "MinMax", {"CenterReduce", "MinMax", "None"});
  addAsString("GeneralizedParetoFactory-DefaultOptimizationAlgorithm", "Cobyla");

  // Gibbs parameters //
  addAsUnsignedInteger("Gibbs-DefaultUpdatingMethod", 0);

  // HistogramFactory //
  addAsUnsignedInteger("HistogramFactory-MaximumBinNumber", 1024);

  // InverseNormalFactory parameters //
  addAsString("InverseNormalFactory-Method", "MLE", {"MLE", "Moments"});

  // InverseWishart parameters //
  addAsScalar("InverseWishart-CDFScaleFactor", 0.5);

  // KernelMixture parameters //
  addAsUnsignedInteger("KernelMixture-PDFCDFDiscretization", 1000);
  addAsBool("KernelMixture-EnableInterpolation", false);

  // KernelSmoothing parameters //
  addAsScalar("KernelSmoothing-AbsolutePrecision", 0.0);
  addAsScalar("KernelSmoothing-CutOffPlugin", 5.0);
  addAsScalar("KernelSmoothing-RelativePrecision", 1.0e-5);
  addAsScalar("KernelSmoothing-ResidualPrecision", 1.0e-10);
  addAsScalar("KernelSmoothing-DefaultShiftScale", 1.0e-5);
  addAsUnsignedInteger("KernelSmoothing-BinNumber", 1024);
  addAsUnsignedInteger("KernelSmoothing-MaximumIteration", 50);
  addAsUnsignedInteger("KernelSmoothing-SmallSize", 250);

  // LogNormal parameters //
  addAsScalar("LogNormal-CharacteristicFunctionSmallSigmaThreshold", 0.2);
  addAsUnsignedInteger("LogNormal-CharacteristicFunctionIntegrationNodes", 256);

  // LogNormalFactory parameters //
  addAsScalar("LogNormalFactory-AbsolutePrecision", 1.0e-12);
  addAsScalar("LogNormalFactory-RelativePrecision", 1.0e-12);
  addAsScalar("LogNormalFactory-ResidualPrecision", 1.0e-12);
  addAsUnsignedInteger("LogNormalFactory-EstimationMethod", 0);
  addAsUnsignedInteger("LogNormalFactory-MaximumIteration", 50);

  // MarginalDistribution parameters //
  addAsBool("MarginalDistribution-UsePDF", true);
  addAsScalar("MarginalDistribution-MaximumError", 1.0e-7);
  addAsString("MarginalDistribution-Rule", "G15K31");
  addAsUnsignedInteger("MarginalDistribution-MaximumSubIntervals", 128);

  // Meixner parameters //
  addAsScalar("MeixnerDistribution-MaximumAbsoluteError", 1.0e-12);
  addAsScalar("MeixnerDistribution-MaximumConstraintError", 1.0e-12);
  addAsScalar("MeixnerDistribution-MaximumObjectiveError", 1.0e-12);
  addAsScalar("MeixnerDistribution-MaximumRelativeError", 1.0e-12);
  addAsUnsignedInteger("MeixnerDistribution-CDFDiscretization", 10000);

  // Mixture parameters //
  addAsScalar("Mixture-SmallWeight", 1.0e-12);
  addAsUnsignedInteger("Mixture-LargeSize", 20);
  addAsUnsignedInteger("Mixture-PDFCDFDiscretization", 1000);
  addAsUnsignedInteger("Mixture-SmallSize", 50);

  // MixtureFactory parameters //
  // EM and CEM stopping rules
  addAsUnsignedInteger("MixtureFactory-DefaultMaximumIterations", 200);
  addAsScalar("MixtureFactory-DefaultEpsilon", 1.0e-3);
  // Clamp of the marginal CDF before the copula density is evaluated
  addAsScalar("MixtureFactory-UniformScoreClamp", 1.0e-12);
  // Strategy repetitions and initialization budget
  addAsUnsignedInteger("MixtureFactory-DefaultNbTry", 1);
  addAsUnsignedInteger("MixtureFactory-DefaultNbTryInInit", 10);
  addAsUnsignedInteger("MixtureFactory-DefaultMaximumIterationsInInit", 5);
  addAsUnsignedInteger("MixtureFactory-DefaultMaximumIterationsInInitSem", 100);
  addAsScalar("MixtureFactory-DefaultEpsilonInInit", 1.0e-3);
  addAsUnsignedInteger("MixtureFactory-DefaultMaximumNbClusters", 10);
  addAsString("MixtureFactory-DefaultCriterion", "BIC", {"BIC", "ICL", "NEC"});
  addAsString("MixtureFactory-DefaultProportions", "FREE", {"FREE", "EQUAL"});
  addAsString("MixtureFactory-DefaultInitialization", "SMALL_EM",
              {"RANDOM", "SMALL_EM", "SEM_INIT", "CEM_INIT", "USER_PARTITION"});
  // Empty component reinitializations and partition draws of the initializer
  addAsUnsignedInteger("MixtureFactory-MaximumReinitializations", 10);
  addAsUnsignedInteger("MixtureFactory-MaximumPartitionDraws", 10);
  // Inner budget of the blocks of the M-step: the TIGHT mode gives a block the
  // tight solver budget, the FAST mode stops it early so that one outer
  // iteration is a partial block coordinate descent step
  addAsUnsignedInteger("MixtureFactory-TightInnerMaximumCallsNumber", 1000);
  addAsScalar("MixtureFactory-TightInnerMaximumAbsoluteError", 1.0e-8);
  addAsUnsignedInteger("MixtureFactory-FastInnerMaximumCallsNumber", 50);
  addAsScalar("MixtureFactory-FastInnerMaximumAbsoluteError", 1.0e-2);
  // Decrease of the stage objective the monotonicity guard of the loop still
  // accepts: a smaller decrease is the rounding of the log sum exp, not the
  // approximation of the marginal blocks
  addAsScalar("MixtureFactory-MonotonicityTolerance", 1.0e-6);
  // Comparison tolerance of the criteria, relative to their magnitude: two
  // cells whose criterion values are within this tolerance are considered
  // equal, and the tie-breaking rules of the selection decide
  addAsScalar("MixtureFactory-CriterionComparisonTolerance", 1.0e-9);
  // Tight or fast M-step, and the policy on optimizer failure
  addAsString("MixtureFactory-MStepMode", "TIGHT", {"TIGHT", "FAST"});
  addAsString("MixtureFactory-OptimizerFailurePolicy", "THROW", {"THROW", "REVERT"});

  // Multinomial parameters //
  addAsScalar("Multinomial-eta", 1.0e-9);
  addAsScalar("Multinomial-smallA", 10.0);

  // MultivariateHypergeometric parameters //
  addAsScalar("MultivariateHypergeometric-eta", 1.0e-9);
  addAsScalar("MultivariateHypergeometric-smallA", 10.0);

  // MultivariatePolya parameters //
  addAsScalar("MultivariatePolya-eta", 1.0e-9);
  addAsScalar("MultivariatePolya-smallA", 10.0);

  // PolyaFactory parameters //
  addAsScalar("PolyaFactory-AbsolutePrecision", 1.0e-12);
  addAsScalar("PolyaFactory-RelativePrecision", 1.0e-12);
  addAsScalar("PolyaFactory-ResidualPrecision", 1.0e-12);
  addAsUnsignedInteger("PolyaFactory-MaximumIteration", 50);

  // Normal parameters //
  addAsScalar("Normal-MinimumCDFEpsilon", 5.0e-2);
  addAsUnsignedInteger("Normal-MarginalIntegrationNodesNumber", 16);
  addAsUnsignedInteger("Normal-MaximumNumberOfPoints", 10000000);
  addAsUnsignedInteger("Normal-MinimumNumberOfPoints", 100000);
  addAsString("Normal-RectangularProbabilityAlgorithm", "Genz", {"Genz", "Ridgway"});
  addAsUnsignedInteger("Normal-SmallDimension", 6);

  // NormalCopulaFactory parameters //
  addAsScalar("NormalCopulaFactory-RegularizationEpsilon", 1.0e-12);

  // ParetoFactory parameters //
  addAsScalar("ParetoFactory-AlphaUpperBound", 1000.0);

  // ProductDistribution parameters //
  addAsScalar("ProductDistribution-LargeCharacteristicFunctionArgument", 10.0);

  // RatioDistribution parameters //
  addAsScalar("RatioDistribution-InverseMomentRelativeError", 1.0e-3);

  // RiceFactory parameters //
  addAsScalar("RiceFactory-AbsolutePrecision", 1.0e-12);
  addAsScalar("RiceFactory-RelativePrecision", 1.0e-12);
  addAsScalar("RiceFactory-ResidualPrecision", 1.0e-12);
  addAsUnsignedInteger("RiceFactory-MaximumIteration", 10);

  // TrapezoidalFactory parameters //
  addAsScalar("TrapezoidalFactory-RhoBeg", 0.1);
  addAsScalar("TrapezoidalFactory-RhoEnd", 1.0e-5);
  addAsUnsignedInteger("TrapezoidalFactory-MaximumIteration", 2000);

  // TruncatedDistribution parameters //
  addAsScalar("TruncatedDistribution-DefaultThresholdRealization", 0.5);
  addAsUnsignedInteger("TruncatedDistribution-MinimumEffectiveSampleSize", 100);

  // TruncatedNormalFactory parameters //
  addAsScalar("TruncatedNormalFactory-SigmaLowerBound", 1.0e-4);

  // TruncatedOverMesh parameters //
  addAsBool("TruncatedOverMesh-UseRejection", false);
  addAsString("TruncatedOverMesh-OptimizationAlgorithm", "TNC");
  addAsUnsignedInteger("TruncatedOverMesh-MarginalIntegrationNodesNumber", 64);
  addAsUnsignedInteger("TruncatedOverMesh-MaximumIntegrationNodesNumber", 262144);

  // PushForwardDistribution parameters //
  addAsScalar("PushForwardDistribution-SolverResidualTolerance", 1.0e-5);
  addAsScalar("PushForwardDistribution-CoAreaConstraintTolerance", 1.0e-12);
  addAsScalar("PushForwardDistribution-CoAreaTailEpsilon", 1.0e-16);
  addAsScalar("PushForwardDistribution-CoAreaErrorFloor", 1.0e-7);
  addAsScalar("PushForwardDistribution-CoAreaMaximumError", 1.0e-14);
  addAsUnsignedInteger("PushForwardDistribution-CoAreaMaximumSubIntervals", 100);
  addAsUnsignedInteger("PushForwardDistribution-CoAreaMaximumExtensions", 16);
  addAsUnsignedInteger("PushForwardDistribution-NonlinearCoAreaDiscretization", 128);
  addAsUnsignedInteger("PushForwardDistribution-NonlinearCoAreaSurfaceDiscretization", 48);
  addAsUnsignedInteger("PushForwardDistribution-NonlinearCoAreaVolumeDiscretization", 12);
  addAsScalar("PushForwardDistribution-NonlinearCoAreaLevelTolerance", 1.0e-12);
  addAsBool("PushForwardDistribution-NonlinearCoAreaContinuation", true);
  addAsUnsignedInteger("PushForwardDistribution-MaximumBisections", 64);
  addAsScalar("PushForwardDistribution-RangeMargin", 0.025);
  addAsScalar("PushForwardDistribution-DegenerateSearchIntervalHalfWidth", 1.0);
  addAsUnsignedInteger("PushForwardDistribution-SampleSize", 10000);
  addAsUnsignedInteger("PushForwardDistribution-MomentsMaximumDimension", 4);
  addAsUnsignedInteger("PushForwardDistribution-PreimageSearchSampleSize", 256);
  addAsUnsignedInteger("PushForwardDistribution-NewtonMaximumIterations", 50);
  addAsScalar("PushForwardDistribution-NewtonStepReduction", 0.5);

  // PushForwardOverMesh parameters //
  addAsScalar("PushForwardOverMesh-OnSimplexEpsilon", 1.0e-10);

  // MaximumLikelihoodFactory parameters //
  addAsScalar("MaximumLikelihoodFactory-MaximumAbsoluteError", 1.0e-10);
  addAsScalar("MaximumLikelihoodFactory-MaximumConstraintError", 1.0e-10);
  addAsScalar("MaximumLikelihoodFactory-MaximumObjectiveError", 1.0e-10);
  addAsScalar("MaximumLikelihoodFactory-MaximumRelativeError", 1.0e-10);
  addAsString("MaximumLikelihoodFactory-DefaultOptimizationAlgorithm", "TNC");
  addAsUnsignedInteger("MaximumLikelihoodFactory-MaximumCallsNumber", 1000);
  addAsBool("MaximumLikelihoodFactory-DefaultUseMultiStart", false);
  addAsUnsignedInteger("MaximumLikelihoodFactory-DefaultMultiStartNbPoints", 10);

  // LeastSquaresDistributionFactory parameters //
  addAsScalar("LeastSquaresDistributionFactory-MaximumAbsoluteError", 1.0e-10);
  addAsScalar("LeastSquaresDistributionFactory-MaximumConstraintError", 1.0e-10);
  addAsScalar("LeastSquaresDistributionFactory-MaximumObjectiveError", 1.0e-10);
  addAsScalar("LeastSquaresDistributionFactory-MaximumRelativeError", 1.0e-10);
  addAsUnsignedInteger("LeastSquaresDistributionFactory-MaximumCallsNumber", 1000);

  // MarginalUniformOrderStatistics parameters //
  addAsUnsignedInteger("MarginalUniformOrderStatistics-LargeCaseCDF", 1000);
  addAsUnsignedInteger("MarginalUniformOrderStatistics-MaximumCallsNumber", 1000000);

  // MethodOfMomentsFactory parameters //
  addAsScalar("MethodOfMomentsFactory-MaximumAbsoluteError", 1.0e-10);
  addAsScalar("MethodOfMomentsFactory-MaximumConstraintError", 1.0e-10);
  addAsScalar("MethodOfMomentsFactory-MaximumObjectiveError", 1.0e-10);
  addAsScalar("MethodOfMomentsFactory-MaximumRelativeError", 1.0e-10);
  addAsUnsignedInteger("MethodOfMomentsFactory-MaximumCallsNumber", 1000);

  // QuantileMatchingFactory parameters //
  addAsScalar("QuantileMatchingFactory-MaximumAbsoluteError", 1.0e-10);
  addAsScalar("QuantileMatchingFactory-MaximumConstraintError", 1.0e-10);
  addAsScalar("QuantileMatchingFactory-MaximumObjectiveError", 1.0e-10);
  addAsScalar("QuantileMatchingFactory-MaximumRelativeError", 1.0e-10);
  addAsUnsignedInteger("QuantileMatchingFactory-MaximumCallsNumber", 1000);

  // Student parameters //
  addAsScalar("Student-MinimumCDFEpsilon", 5.0e-2);
  addAsScalar("Student-CDFScaleFactor", 4.0);
  addAsUnsignedInteger("Student-MarginalIntegrationNodesNumber", 16);
  addAsUnsignedInteger("Student-MaximumNumberOfPoints", 10000000);
  addAsUnsignedInteger("Student-MinimumNumberOfPoints", 100000);
  addAsString("Student-RectangularProbabilityAlgorithm", "Genz", {"Genz", "Ridgway"});
  addAsUnsignedInteger("Student-SmallDimension", 6);

  // StudentFactory parameters //
  addAsScalar("StudentFactory-NuMax", 1.0e3);

  // MaximumLikelihoodFactory parameters //
  addAsScalar("StudentCopulaFactory-MaximumAbsoluteError", 1.0e-10);
  addAsScalar("StudentCopulaFactory-MaximumConstraintError", 1.0e-10);
  addAsScalar("StudentCopulaFactory-MaximumObjectiveError", 1.0e-10);
  addAsScalar("StudentCopulaFactory-MaximumRelativeError", 1.0e-10);
  addAsScalar("StudentCopulaFactory-NuMin", 2.0);
  addAsScalar("StudentCopulaFactory-NuMax", 1e2);
  addAsScalar("StudentCopulaFactory-NuStart", 5.0);
  addAsString("StudentCopulaFactory-DefaultOptimizationAlgorithm", "Cobyla");
  addAsUnsignedInteger("StudentCopulaFactory-MaximumCallsNumber", 1000);

  // Genz parameters //

  addAsUnsignedInteger("Genz-DefaultSampleSize", 1048576);
  addAsString("Genz-LowDiscrepancySequence", "SobolSequence");

  // Ridgway parameters //

  addAsUnsignedInteger("Ridgway-DefaultParticleNumber", 1000);
  addAsScalar("Ridgway-DefaultAlpha", 0.5);
  addAsUnsignedInteger("Ridgway-DefaultStudentSampleSize", 1024);
  addAsUnsignedInteger("Ridgway-UniformPoolSize", 1048576);
  addAsString("Ridgway-LowDiscrepancySequence", "SobolSequence");

  // FiniteDiscreteDistribution parameters //
  addAsUnsignedInteger("FiniteDiscreteDistribution-SmallSize", 10000);

  // Manifold parameters //
  addAsScalar("Manifold-Epsilon", 1.0e-10);

  // ManifoldMappedDistribution parameters //
  addAsUnsignedInteger("ManifoldMappedDistribution-SampleSize", 10000);

  // UniformOverMesh parameters //
  addAsScalar("UniformOverMesh-OnManifoldEpsilon", 1.0e-10);
  addAsUnsignedInteger("UniformOverMesh-MarginalIntegrationNodesNumber", 64);
  addAsUnsignedInteger("UniformOverMesh-MaximumIntegrationNodesNumber", 262144);

  // VonMisesFactory parameters //
  addAsScalar("VonMisesFactory-AbsolutePrecision", 1.0e-12);
  addAsScalar("VonMisesFactory-RelativePrecision", 1.0e-12);
  addAsScalar("VonMisesFactory-ResidualPrecision", 1.0e-12);
  addAsUnsignedInteger("VonMisesFactory-MaximumIteration", 10);

  // VonMisesFisherFactory parameters //
  addAsScalar("VonMisesFisherFactory-AbsolutePrecision", 1.0e-12);
  addAsScalar("VonMisesFisherFactory-RelativePrecision", 1.0e-12);
  addAsScalar("VonMisesFisherFactory-ResidualPrecision", 1.0e-12);
  addAsUnsignedInteger("VonMisesFisherFactory-MaximumIteration", 10);

  // Kent parameters //
  addAsScalar("Kent-OrthogonalityThreshold", 1.0e-12);
  addAsUnsignedInteger("Kent-MaximumIteration", 50);

  // KentFactory parameters //
  addAsScalar("KentFactory-AbsolutePrecision", 1.0e-8);

  // Bingham parameters //
  addAsScalar("Bingham-OrthogonalityThreshold", 1.0e-12);
  addAsUnsignedInteger("Bingham-MaximumIteration", 200);
  addAsUnsignedInteger("BinghamFactory-MaximumIterations", 20);

  // MatrixFisher parameters //
  addAsScalar("MatrixFisher-OrthogonalityThreshold", 1.0e-12);
  addAsUnsignedInteger("MatrixFisher-QuadratureOrder", 50);
  addAsScalar("MatrixFisher-QuadratureGrowthFactor", 7.0);
  addAsScalar("MatrixFisher-MaximumConcentration", 100.0);
  addAsUnsignedInteger("MatrixFisherFactory-MaximumIterations", 20);

  // RiemannianGaussian parameters //
  addAsScalar("RiemannianGaussian-PositiveDefiniteThreshold", 1.0e-12);
  addAsScalar("RiemannianGaussian-LogJacobianTaylorThreshold", 1.0e-3);
  addAsUnsignedInteger("RiemannianGaussian-GaussHermiteMaximumPoints", 4096);

  // RiemannianGaussianFactory parameters //
  addAsScalar("RiemannianGaussianFactory-StepSize", 0.1);
  addAsScalar("RiemannianGaussianFactory-Tolerance", 1.0e-8);
  addAsUnsignedInteger("RiemannianGaussianFactory-MaximumIteration", 100);

  // WrappedNormal parameters //
  addAsUnsignedInteger("WrappedNormal-MaxLatticeTerms", 100000);
  addAsUnsignedInteger("WrappedNormal-QuadratureMaximumPoints", 1048576);

  // WrappedNormalFactory parameters //
  addAsScalar("WrappedNormalFactory-DefaultPeriod", 6.283185307179586);

  // UniformOverMeshFactory parameters //
  addAsUnsignedInteger("UniformOverMeshFactory-NearestNeighbors", 12);
  addAsScalar("UniformOverMeshFactory-MinimumAreaFactor", 1.0e-3);

  // Wishart parameters //
  addAsScalar("Wishart-CDFScaleFactor", 0.5);

  // AliMikhailHaqCopulaFactory parameters //
  addAsScalar("AliMikhailHaqCopulaFactory-ThetaEpsilon", 1.0e-14);

  // FrankCopulaFactory parameters //
  addAsScalar("FrankCopulaFactory-AbsolutePrecision", 1.0e-14);
  addAsScalar("FrankCopulaFactory-RelativePrecision", 1.0e-14);
  addAsScalar("FrankCopulaFactory-ResidualPrecision", 1.0e-14);
  addAsUnsignedInteger("FrankCopulaFactory-MaximumIteration", 100);

  // LinearCombinationDistribution parameters //
  addAsBool("LinearCombinationDistribution-SimplifyAtoms", true);
  addAsScalar("LinearCombinationDistribution-DefaultAlpha", 5.0);
  addAsScalar("LinearCombinationDistribution-DefaultBeta", 8.5);
  addAsScalar("LinearCombinationDistribution-DefaultCDFEpsilon", 1.0e-10);
  addAsScalar("LinearCombinationDistribution-DefaultPDFEpsilon", 1.0e-10);
  addAsUnsignedInteger("LinearCombinationDistribution-DefaultBlockMax", 16);
  addAsUnsignedInteger("LinearCombinationDistribution-DefaultBlockMin", 3);
  addAsUnsignedInteger("LinearCombinationDistribution-DefaultMaxSize", 16777216);
  addAsUnsignedInteger("LinearCombinationDistribution-MaximumSupportSize", 2048);
  addAsUnsignedInteger("LinearCombinationDistribution-MaximumPDFLevel", 100);
  addAsBool("LinearCombinationDistribution-BetaAdaptation", true);
  addAsScalar("LinearCombinationDistribution-BetaAdaptationEpsilon", 1.0e-6);
  addAsScalar("LinearCombinationDistribution-MaximumBeta", 64.0);
  addAsScalar("LinearCombinationDistribution-BandwidthConvergenceEpsilon", 1.0e-9);
  addAsUnsignedInteger("LinearCombinationDistribution-ProjectionDefaultSize", 25);
  addAsUnsignedInteger("LinearCombinationDistribution-SmallSize", 100);

  // Evaluation parameters //
  addAsScalar("Evaluation-ParameterEpsilon", 1.0e-7);
  addAsUnsignedInteger("Evaluation-DefaultPointNumber", 129);

  // DualLinearCombinationEvaluation //
  addAsScalar("DualLinearCombinationEvaluation-SmallCoefficient", 0.0);

  // LinearCombinationEvaluation //
  addAsScalar("LinearCombinationEvaluation-SmallCoefficient", 0.0);

  // LinearCombinationFunction //
  addAsBool("LinearCombinationFunction-MergeDuplicates", false);

  // DistFunc parameters //
  addAsScalar("DistFunc-Precision", 1.0e-14);
  addAsUnsignedInteger("DistFunc-MaximumIteration", 5000);

  // KFactor parameters //
  addAsScalar("KFactor-Precision", 1.0e-8);
  addAsScalar("KFactor-RMax", 8.5);
  addAsUnsignedInteger("KFactor-DefaultIntegrationNodesNumber", 256);
  addAsUnsignedInteger("KFactor-MaximumIteration", 32);

  // RootStrategyImplementation parameters //
  addAsScalar("RootStrategy-DefaultMaximumDistance", 8.0);
  addAsScalar("RootStrategy-DefaultStepSize", 1.0);

  // SimulationAlgorithm parameters //
  addAsScalar("SimulationAlgorithm-DefaultMaximumCoefficientOfVariation", 1.0e-1);
  addAsScalar("SimulationAlgorithm-DefaultMaximumStandardDeviation", 0.0);
  addAsScalar("SimulationAlgorithm-DefaultMaximumTimeDuration", -1.0);
  addAsUnsignedInteger("SimulationAlgorithm-DefaultBlockSize", 1);
  addAsUnsignedInteger("SimulationAlgorithm-DefaultMaximumOuterSampling", 1000);

  // ProbabilitySimulationResult parameters //
  addAsBool("ProbabilitySimulationResult-CheckPositiveVariance", false);
  addAsScalar("ProbabilitySimulationResult-DefaultConfidenceLevel", 0.95);

  // ExpectationSimulationAlgorithm parameters //
  addAsString("ExpectationSimulationAlgorithm-DefaultCoefficientOfVariationCriterionType", "MAX", {"NONE", "MAX", "NORM1", "NORM2"});
  addAsString("ExpectationSimulationAlgorithm-DefaultStandardDeviationCriterionType", "NONE", {"NONE", "MAX", "NORM1", "NORM2"});

  // SobolSimulationAlgorithm parameters //
  addAsScalar("SobolSimulationAlgorithm-DefaultIndexQuantileLevel", 0.05);
  addAsScalar("SobolSimulationAlgorithm-DefaultIndexQuantileEpsilon", 1e-1);
  addAsUnsignedInteger("SobolSimulationAlgorithm-DefaultExperimentSize", 1000);

  // SimulationSensitivityAnalysis parameters //
  addAsUnsignedInteger("SimulationSensitivityAnalysis-DefaultSampleMargin", 400);

  // SubsetSampling parameters //
  addAsScalar("SubsetSampling-DefaultConditionalProbability", 0.1);
  addAsScalar("SubsetSampling-DefaultProposalRange", 2.0);
  addAsUnsignedInteger("SubsetSampling-DefaultMaximumOuterSampling", 10000);

  // NAIS parameters //
  addAsScalar("NAIS-DefaultQuantileLevel", 0.25);

  // Cross Entropy Importance Sampling parameters //
  addAsScalar("CrossEntropyImportanceSampling-DefaultQuantileLevel", 0.25);

  // ActiveLearningReliability Algorithm parameters //
  addAsUnsignedInteger("ActiveLearningReliabilityAlgorithm-DefaultSimulationAlgorithmSeed", 0);
  addAsScalar("ActiveLearningReliabilityAlgorithm-DefaultConvergenceUncertaintyFactor", 2.0);
  addAsUnsignedInteger("ActiveLearningReliabilityAlgorithm-DefaultMaximumIterations", 100);

  // DirectionalSampling parameters //
  addAsUnsignedInteger("DirectionalSampling-MeanContributionIntegrationNodesNumber", 255);

  // AdaptiveDirectionalStratification parameters //
  addAsScalar("AdaptiveDirectionalStratification-DefaultGamma", 0.5);
  addAsUnsignedInteger("AdaptiveDirectionalStratification-DefaultMaximumStratificationDimension", 3);
  addAsUnsignedInteger("AdaptiveDirectionalStratification-DefaultNumberOfSteps", 2);

  // LineSampling parameters //
  addAsBool("LineSampling-DefaultSearchOppositeDirection", true);
  addAsBool("LineSampling-DefaultAdaptiveImportantDirection", true);

  // Analytical parameters //
  addAsScalar("Analytical-LimitStateToleranceFactor", 1.15);

  // AnalyticalResult parameters //
  addAsScalar("AnalyticalResult-DefaultWidth", 1.0);
  addAsUnsignedInteger("AnalyticalResult-MeanPointIntegrationNodesNumber", 255);

  // SystemFORM parameters //
  addAsScalar("SystemFORM-MaximalScaling", 1.0e-5);
  addAsScalar("SystemFORM-StartingScaling", 1.0e-13);

  // MultiFORM parameters //
  addAsScalar("MultiFORM-DefaultGamma", 1.1);
  addAsScalar("MultiFORM-DefaultDelta", 0.75);
  addAsUnsignedInteger("MultiFORM-DefaultMaximumDesignPointsNumber", 4);

  // StrongMaximumTest parameters //
  addAsScalar("StrongMaximumTest-DefaultDeltaPrecision", 1.0e-7);
  addAsScalar("StrongMaximumTest-Epsilon", 1.0e-10);

  // CleaningStrategy parameters //
  addAsScalar("CleaningStrategy-DefaultSignificanceFactor", 1.0e-4);
  addAsUnsignedInteger("CleaningStrategy-DefaultMaximumSize", 20);

  // MetaModelAlgorithm parameters //
  addAsScalar("MetaModelAlgorithm-PValueThreshold", 1.0e-3);
  addAsString("MetaModelAlgorithm-ModelSelectionCriterion", "BIC", {"BIC", "AIC", "AICC", "PVALUE"});
  addAsString("MetaModelAlgorithm-NonParametricModel", "Histogram", {"Histogram", "KernelSmoothing"});

  // FunctionalChaosAlgorithm parameters //
  addAsScalar("FunctionalChaosAlgorithm-DefaultMaximumResidual", 1.0e-6);
  addAsScalar("FunctionalChaosAlgorithm-QNorm", 0.5);
  addAsUnsignedInteger("FunctionalChaosAlgorithm-MaximumTotalDegree", 10);
  addAsUnsignedInteger("FunctionalChaosAlgorithm-BasisSize", 0);
  addAsBool("FunctionalChaosAlgorithm-Sparse", false);
  addAsString("FunctionalChaosAlgorithm-FittingAlgorithm", "CorrectedLeaveOneOut", {"CorrectedLeaveOneOut", "KFold", "LeaveOneOut"});

  // SparseExpansion parameters //
  addAsString("SparseExpansion-DecompositionMethod", "SVD", {"SVD", "Cholesky", "QR"});
  addAsUnsignedInteger("SparseExpansion-ConsecutiveIncreases", 2);

  // LeastSquaresExpansion parameters //
  addAsString("LeastSquaresExpansion-DecompositionMethod", "QR", {"SVD", "Cholesky", "QR"});

  // FunctionalChaosResult parameters //
  addAsUnsignedInteger("FunctionalChaosResult-PrintEllipsisSize", 3);
  addAsUnsignedInteger("FunctionalChaosResult-PrintEllipsisThreshold", 1000);
  addAsString("FunctionalChaosResult-PrintFormat", "{:.7g}");
  addAsUnsignedInteger("FunctionalChaosResult-PrintColumnWidth", 15);

  // FunctionalChaosSobolIndices parameters //
  addAsScalar("FunctionalChaosSobolIndices-VariancePartThreshold", 1.0e-2);
  addAsString("FunctionalChaosSobolIndices-PrintFormat", "{:.6f}");
  addAsUnsignedInteger("FunctionalChaosSobolIndices-MaximumNumberOfOutput", 1000);
  addAsUnsignedInteger("FunctionalChaosSobolIndices-PrintColumnWidth", 15);

  // FunctionalChaosValidation parameters //
  addAsBool("FunctionalChaosValidation-ModelSelection", false);

  // LinearModelAlgorithm parameters //
  addAsString("LinearModelAlgorithm-DecompositionMethod", "QR", {"SVD", "Cholesky", "QR"});

  // LinearModelAnalysis parameters //
  addAsUnsignedInteger("LinearModelAnalysis-IdentifiersNumber", 3);
  addAsUnsignedInteger("LinearModelAnalysis-PrintEllipsisThreshold", 20);
  addAsString("LinearModelAnalysis-SmallPValueFormat", "{:.4e}");
  addAsString("LinearModelAnalysis-LargePValueFormat", "{:.4f}");
  addAsUnsignedInteger("LinearModelAnalysis-MinimumSampleSizeForAsymptoticDistributions", 20);
  addAsScalar("LinearModelAnalysis-MinimumSigma", 1.0e-5);

  // LinearModelValidation parameters //
  addAsBool("LinearModelValidation-ModelSelection", false);

  // LinearModelStepwiseAlgorithm parameters //
  addAsScalar("LinearModelStepwiseAlgorithm-Penalty", 2.0);
  addAsUnsignedInteger("LinearModelStepwiseAlgorithm-MaximumIterationNumber", 1000);

  // GeneralLinearModelAlgorithm parameters //
  addAsBool("GeneralLinearModelAlgorithm-KeepCovariance", true);
  addAsBool("GeneralLinearModelAlgorithm-OptimizeParameters", true);
  addAsBool("GeneralLinearModelAlgorithm-UnbiasedVariance", true);
  addAsBool("GeneralLinearModelAlgorithm-UseAnalyticalAmplitudeEstimate", true);
  addAsScalar("GeneralLinearModelAlgorithm-DefaultOptimizationLowerBound", 1.0e-2);
  addAsScalar("GeneralLinearModelAlgorithm-DefaultOptimizationScaleFactor", 2.0);
  addAsScalar("GeneralLinearModelAlgorithm-DefaultOptimizationUpperBound", 1.0e2);
  addAsScalar("GeneralLinearModelAlgorithm-MeanEpsilon", 1.0e-12);
  addAsString("GeneralLinearModelAlgorithm-DefaultOptimizationAlgorithm", "TNC");
  addAsString("GeneralLinearModelAlgorithm-LinearAlgebra", "LAPACK", {"LAPACK", "HMAT"});

  // GaussianProcessFitter parameters //
  addAsBool("GaussianProcessFitter-KeepCovariance", true);
  addAsBool("GaussianProcessFitter-OptimizationNormalization", true);
  addAsBool("GaussianProcessFitter-OptimizeParameters", true);
  addAsBool("GaussianProcessFitter-UnbiasedVariance", true);
  addAsBool("GaussianProcessFitter-UseAnalyticalAmplitudeEstimate", true);
  addAsScalar("GaussianProcessFitter-DefaultOptimizationLowerBound", 1.0e-2);
  addAsScalar("GaussianProcessFitter-DefaultOptimizationUpperBound", 1.0e2);
  addAsScalar("GaussianProcessFitter-DefaultOptimizationNuggetLowerBound", 1.0e-12);
  addAsScalar("GaussianProcessFitter-OptimizationLowerBoundScaleFactor", 1.0e-3);
  addAsScalar("GaussianProcessFitter-OptimizationUpperBoundScaleFactor", 2.0);
  addAsString("GaussianProcessFitter-DefaultOptimizationAlgorithm", "Cobyla");
  addAsString("GaussianProcessFitter-LinearAlgebra", "LAPACK", {"LAPACK", "HMAT", "HODLR"});

  // GaussianProcessConditionalCovariance parameters //
  addAsScalar("GaussianProcessConditionalCovariance-DefaultConfidenceLevel", 0.95);

  // GaussianProcessRegressionCrossValidation- parameters //
  addAsUnsignedInteger("GaussianProcessRegressionCrossValidation-DefaultBlockSize", 100);

  // KrigingAlgorithm parameters //
  addAsString("KrigingAlgorithm-LinearAlgebra", "LAPACK", {"LAPACK", "HMAT"});

  // SquaredExponential parameters //
  addAsScalar("SquaredExponential-DefaultTheta", 1.0);

  // AbsoluteExponential parameters //
  addAsScalar("AbsoluteExponential-DefaultTheta", 1.0);

  // GeneralizedExponential parameters //
  addAsScalar("GeneralizedExponential-DefaultTheta", 1.0);

  // MaternModel parameters //
  addAsScalar("MaternModel-DefaultNu", 1.5);
  addAsScalar("MaternModel-DefaultTheta", 1.0);

  // WeightedExperimentImplementation parameters //
  addAsUnsignedInteger("WeightedExperiment-DefaultSize", 100);

  // SmolyakExperiment parameters //
  addAsScalar("SmolyakExperiment-MergeRelativeEpsilon", 1.0e-8);
  addAsScalar("SmolyakExperiment-MergeAbsoluteEpsilon", 1.0e-8);
  addAsBool("SmolyakExperiment-MergeQuadrature", true);

  // GaussProductExperiment parameters //
  addAsUnsignedInteger("GaussProductExperiment-DefaultMarginalSize", 5);

  // HyperbolicAnisotropicEnumerateFunction parameters //
  addAsScalar("HyperbolicAnisotropicEnumerateFunction-DefaultQ", 0.4);

  // MarginalTransformationEvaluation parameters //
  addAsBool("MarginalTransformationEvaluation-Simplify", true);
  addAsScalar("MarginalTransformationEvaluation-DefaultTailThreshold", 0.99);
  addAsScalar("MarginalTransformationEvaluation-ParametersEpsilon", 1.0e-14);

  // DistributionImplementation parameters //
  addAsBool("Distribution-MinimumVolumeLevelSetBySampling", false);
  addAsBool("Distribution-Parallel", true);
  addAsBool("Distribution-ScaleColorsDiscretePDF", true);
  addAsBool("Distribution-ShowSupportDiscretePDF", true);
  addAsBool("Distribution-UseCovarianceAdaptiveAlgorithm", true);
  addAsScalar("Distribution-QMin", 0.15);
  addAsScalar("Distribution-QMax", 0.85);
  addAsScalar("Distribution-DefaultQuantileEpsilon", 1.0e-12);
  addAsScalar("Distribution-DefaultPDFEpsilon", 1.0e-14);
  addAsScalar("Distribution-DefaultCDFEpsilon", 1.0e-14);
  addAsScalar("Distribution-DiscreteDrawPDFScaling", 0.25);
  addAsString("Distribution-EntropySamplingMethod", "MonteCarlo", {"MonteCarlo", "QuasiMonteCarlo"});
  addAsString("Distribution-RoughnessSamplingMethod", "MonteCarlo", {"MonteCarlo", "QuasiMonteCarlo"});
  addAsString("Distribution-SupportPointStyleDiscretePDF", "dot");
  addAsScalar("Distribution-TailDependenceEpsilon", 1.0e-12);
  addAsScalar("Distribution-TailDependenceMargin", 1.0e-3);
  addAsUnsignedInteger("Distribution-CharacteristicFunctionNMax", 1000000);
  addAsUnsignedInteger("Distribution-DefaultCDFIteration", 10000);
  addAsUnsignedInteger("Distribution-DefaultIntegrationNodesNumber", 255);
  addAsUnsignedInteger("Distribution-DefaultLevelNumber", 10);
  addAsUnsignedInteger("Distribution-DefaultPointNumber", 129);
  addAsUnsignedInteger("Distribution-DefaultQuantileIteration", 100);
  addAsUnsignedInteger("Distribution-EntropySamplingSize", 524288);
  addAsUnsignedInteger("Distribution-MinimumVolumeLevelSetSamplingSize", 16384);
  addAsUnsignedInteger("Distribution-SmallDimensionEntropy", 3);
  addAsUnsignedInteger("Distribution-RoughnessSamplingSize", 524288);
  addAsUnsignedInteger("Distribution-SmallDimensionRoughness", 3);
  addAsUnsignedInteger("Distribution-SmallSupport", 10);
  addAsScalar("Distribution-SupportEpsilon", 1.0e-14);
  addAsUnsignedInteger("Distribution-MaximumSupportSizeForRankCorrelation", 100000);

  // DiscreteMarkovChain parameters //
  addAsString("DiscreteMarkovChain-DOTArcColor", "black");
  addAsString("DiscreteMarkovChain-DOTLayout", "dot");
  addAsString("DiscreteMarkovChain-DOTNodeColor", "black");
  addAsString("DiscreteMarkovChain-DOTNodeShape", "oval");
  addAsScalar("DiscreteMarkovChain-ProbabilitySumPrecision", 1.0e-6);

  // DistributionFactoryImplementation parameters //
  addAsScalar("DistributionFactory-BootstrapErrorTolerance", 0.1);
  addAsUnsignedInteger("DistributionFactory-DefaultBootstrapSize", 100);

  // OrderStatisticsMarginalChecker //
  addAsScalar("OrderStatisticsMarginalChecker-OptimizationEpsilon", 1.0e-7);
  addAsUnsignedInteger("OrderStatisticsMarginalChecker-QuantileIteration", 100);

  // MaximumEntropyOrderStatisticsDistribution //
  addAsBool("MaximumEntropyOrderStatisticsDistribution-CheckMarginals", true);
  addAsBool("MaximumEntropyOrderStatisticsDistribution-UseApproximation", false);
  addAsScalar("MaximumEntropyOrderStatisticsDistribution-SupportShift", 1.0e-15);
  addAsUnsignedInteger("MaximumEntropyOrderStatisticsDistribution-CDFIntegrationNodesNumber", 16);
  addAsUnsignedInteger("MaximumEntropyOrderStatisticsDistribution-ExponentialFactorDiscretization", 100);
  addAsUnsignedInteger("MaximumEntropyOrderStatisticsDistribution-MaximumApproximationSubdivision", 2);
  addAsUnsignedInteger("MaximumEntropyOrderStatisticsDistribution-MaximumQuantileIteration", 10);

  // HMatrix parameters //
  addAsBool("HMatrix-ForceSequential", false);
  addAsString("HMatrix-ParallelSolver", "starpu");
  addAsString("HMatrix-Admissibility", "standard");
  addAsScalar("HMatrix-AdmissibilityFactor", 100.0);
  addAsScalar("HMatrix-AssemblyEpsilon", 1.0e-4);
  addAsScalar("HMatrix-LargestEigenValueRelativeError", 1.0e-1);
  addAsScalar("HMatrix-RegularizationEpsilon", 1.0e-4);
  addAsScalar("HMatrix-RegularizationWarnThreshold", 1.0e-4);
  addAsScalar("HMatrix-RecompressionEpsilon", 1.0e-4);
  addAsScalar("HMatrix-ValidationError", 0.0);
  addAsString("HMatrix-ClusteringAlgorithm", "median", {"median", "geometric", "hybrid"});
  addAsString("HMatrix-CompressionMethod", "AcaRandom", {"Svd", "AcaFull", "AcaPartial", "AcaPlus", "AcaRandom"});
  addAsString("HMatrix-FactorizationMethod", "LLt", {"LU", "LDLt", "LLt"});
  addAsUnsignedInteger("HMatrix-FactorizationIterations", 10);
  addAsUnsignedInteger("HMatrix-LargestEigenValueIterations", 10);
  addAsUnsignedInteger("HMatrix-MaxLeafSize", 250);
  addAsUnsignedInteger("HMatrix-ClusteringMaxDof", 250);
  addAsUnsignedInteger("HMatrix-ValidationDump", 0);
  addAsUnsignedInteger("HMatrix-ValidationRerun", 0);

  // HODLRMatrix parameters //
  addAsScalar("HODLRMatrix-AssemblyEpsilon", 1e-10);
  addAsScalar("HODLRMatrix-RecompressionEpsilon", 1.0e-6);
  addAsString("HODLRMatrix-CompressionMethod", "AcaPartial", {"AcaPartial", "AcaRandom"});
  addAsBool("HODLRMatrix-ParallelAssembly", false);
  addAsUnsignedInteger("HODLRMatrix-MinLeafSize", 250);
  addAsUnsignedInteger("HODLRMatrix-MaxRank", 0);
  addAsUnsignedInteger("HODLRMatrix-FactorizationIterations", 20);
  addAsUnsignedInteger("HODLRMatrix-DenseThreshold", 256);
  addAsScalar("HODLRMatrix-RegularizationEpsilon", 1.0e-7);
  addAsScalar("HODLRMatrix-RegularizationWarnThreshold", 1.0e-4);
  addAsScalar("HODLRMatrix-MaxRegularization", 1.0);
  addAsBool("HODLRMatrix-RecompressCorrections", true);
  addAsBool("HODLRMatrix-ProfileFactorization", false);
  addAsBool("HODLRMatrix-StackTruncation", true);
  addAsScalar("HODLRMatrix-StackTruncationFactor", 0.1);
  addAsScalar("HODLRMatrix-RegularizationFactor", 2.0);
  addAsScalar("HODLRMatrix-PivotFloorFactor", 1.0e-12);
  addAsScalar("HODLRMatrix-CorruptionCapFactor", 1000.0);
  addAsScalar("HODLRMatrix-InitialLambda", 1e-4);
  addAsScalar("HODLRMatrix-LeafSeedCap", 0.05);
  addAsUnsignedInteger("HODLRMatrix-RegularizationAttempts", 60);
  addAsScalar("HODLRMatrix-Nugget", 0.0);
  addAsBool("HODLRMatrix-UseSpatialOrdering", true);

  // GaussianProcess parameters //
  addAsUnsignedInteger("GaussianProcess-GibbsMaximumIteration", 100);

  // SpectralGaussianProcess parameters //
  addAsScalar("SpectralGaussianProcess-StartingScaling", 1.0e-13);
  addAsScalar("SpectralGaussianProcess-MaximalScaling", 1.0e-5);
  addAsUnsignedInteger("SpectralGaussianProcess-CholeskyCacheSize", 16384);

  // CirculantEmbeddingGaussianProcess parameters //
  addAsUnsignedInteger("CirculantEmbeddingGaussianProcess-MaximumIteration", 20);

  // WhittleFactory parameters //
  addAsScalar("WhittleFactory-DefaultRhoBeg", 0.1);
  addAsScalar("WhittleFactory-DefaultRhoEnd", 1.0e-10);
  addAsScalar("WhittleFactory-DefaultStartingPointScale", 1.0);
  addAsScalar("WhittleFactory-RootEpsilon", 1.0e-6);
  addAsUnsignedInteger("WhittleFactory-DefaultMaximumCallsNumber", 2000);

  // BoxCoxFactory parameters //
  addAsScalar("BoxCoxFactory-DefaultRhoBeg", 0.1);
  addAsScalar("BoxCoxFactory-DefaultRhoEnd", 1.0e-10);
  addAsUnsignedInteger("BoxCoxFactory-DefaultMaximumCallsNumber", 2000);
  addAsUnsignedInteger("BoxCoxFactory-DefaultPointNumber", 201);

  // VisualTest parameters //
  addAsUnsignedInteger("VisualTest-CloudSmallSize", 100);
  addAsUnsignedInteger("VisualTest-CloudMediumSize", 1000);
  addAsUnsignedInteger("VisualTest-KendallPlot-MonteCarloSize", 100);
  addAsScalar("VisualTest-DependenceConfidenceLevel", 0.95);
  addAsScalar("VisualTest-DrawPairsMarginals-AxesMargin", 0.10);

  // RandomWalkMetropolisHastings parameters //
  addAsScalar("RandomWalkMetropolisHastings-DefaultAdaptationExpansionFactor", 1.2);
  addAsScalar("RandomWalkMetropolisHastings-DefaultAdaptationLowerBound", 0.117); // = 0.5 * 0.234
  addAsScalar("RandomWalkMetropolisHastings-DefaultAdaptationShrinkFactor", 0.8);
  addAsScalar("RandomWalkMetropolisHastings-DefaultAdaptationUpperBound", 0.468); // = 2.0 * 0.234
  addAsUnsignedInteger("RandomWalkMetropolisHastings-DefaultAdaptationPeriod", 30);

  // MetropolisHastingsImplementation parameters //
  addAsUnsignedInteger("RandomWalkMetropolisHastings-DefaultBurnIn", 1000);

  // GaussianLinearCalibration parameters //
  addAsString("GaussianLinearCalibration-Method", "QR", {"SVD", "Cholesky", "QR"});
  addAsString("GaussianLinearCalibration-BoundsHandling", "ActiveSet", {"ActiveSet", "Truncated"});

  // LinearLeastSquaresCalibration parameters //
  addAsScalar("LinearLeastSquaresCalibration-Regularization", 1e-12);
  addAsScalar("LinearLeastSquaresCalibration-ActiveBoundTolerance", 1e-6);
  addAsString("LinearLeastSquaresCalibration-Method", "QR", {"SVD", "Cholesky", "QR"});

  // NonLinearLeastSquaresCalibration parameters //
  addAsUnsignedInteger("NonLinearLeastSquaresCalibration-BootstrapSize", 100);

  // GaussianNonLinearCalibration parameters //
  addAsUnsignedInteger("GaussianNonLinearCalibration-BootstrapSize", 100);
  addAsString("GaussianNonLinearCalibration-BoundsHandling", "ActiveSet", {"ActiveSet", "Truncated"});

  // CalibrationResult parameters //
  addAsString("CalibrationResult-PriorLineStyle", "dashed");
  addAsString("CalibrationResult-PosteriorLineStyle", "dotdash");
  addAsString("CalibrationResult-ObservationLineStyle", "solid");
  addAsString("CalibrationResult-PriorPointStyle", "circle");
  addAsString("CalibrationResult-PosteriorPointStyle", "diamond");
  addAsString("CalibrationResult-ObservationPointStyle", "fsquare");

  // ARMA parameters //
  addAsScalar("ARMA-MeanEpsilon", 1.0e-14);

  // ARMALikelihoodFactory parameters //
  addAsScalar("ARMALikelihoodFactory-DefaultRhoBeg", 0.01);
  addAsScalar("ARMALikelihoodFactory-DefaultRhoEnd", 1.0e-10);
  addAsScalar("ARMALikelihoodFactory-RootEpsilon", 1.0e-6);
  addAsUnsignedInteger("ARMALikelihoodFactory-DefaultMaximumCallsNumber", 10000);

  // FittingTest parameters //
  addAsBool("FittingTest-ChiSquaredCheckSample", true);
  addAsScalar("FittingTest-LillieforsPrecision", 0.01);
  addAsUnsignedInteger("FittingTest-ChiSquaredMinimumBinCount", 5);
  addAsUnsignedInteger("FittingTest-LillieforsMinimumSamplingSize", 10);
  addAsUnsignedInteger("FittingTest-LillieforsMaximumSamplingSize", 100000);
  addAsScalar("FittingTest-CopulaPrecision", 0.01);
  addAsUnsignedInteger("FittingTest-CopulaMinimumSamplingSize", 10);
  addAsUnsignedInteger("FittingTest-CopulaMaximumSamplingSize", 1000);

  // PenalizedLeastSquaresAlgorithm parameters //
  addAsBool("PenalizedLeastSquaresAlgorithm-UseNormal", false);

  // LeastSquaresMetaModelSelection parameters //
  addAsScalar("LeastSquaresMetaModelSelection-ErrorThreshold", 0.0);
  addAsScalar("LeastSquaresMetaModelSelection-MaximumError", 0.5);
  addAsScalar("LeastSquaresMetaModelSelection-MaximumErrorFactor", 2.0);
  addAsString("LeastSquaresMetaModelSelection-DecompositionMethod", "SVD", {"SVD", "Cholesky", "QR"});
  addAsUnsignedInteger("LeastSquaresMetaModelSelection-SmallBasisSize", 10);

  // SimplicialCubature parameters //
  addAsScalar("SimplicialCubature-DefaultMaximumAbsoluteError", 0.0);
  addAsScalar("SimplicialCubature-DefaultMaximumRelativeError", 1.0e-5);
  addAsUnsignedInteger("SimplicialCubature-DefaultMaximumCallsNumber", 100000);
  addAsUnsignedInteger("SimplicialCubature-DefaultRule", 3);
  addAsUnsignedInteger("SimplicialCubature-EvaluationBlockSize", 2048);
  addAsUnsignedInteger("SimplicialCubature-MaximumRefinementNumber", 2048);
  addAsUnsignedInteger("SimplicialCubature-MarginalDiscretizationIntervalsNumber", 1);

  // SparseMethod parameters //
  addAsScalar("SparseMethod-ErrorThreshold", 1.0e-3);
  addAsScalar("SparseMethod-MaximumErrorFactor", 2.0);

  // SlicedInverseRegression parameters //
  addAsUnsignedInteger("SlicedInverseRegression-DefaultSliceNumber", 10);

  // CholeskyMethod parameters //
  addAsUnsignedInteger("CholeskyMethod-LargeCase", 128);

  // LinearModelResult parameters //
  addAsString("LinearModelResult-DecompositionMethod", "QR", {"SVD", "Cholesky", "QR"});

  // Classifier parameters //
  addAsBool("Classifier-Parallel", true);

  // viewer.View parameters //
  addAsString("View-ImageFormat", "png");
}

void ResourceMap::reset()
{
  const std::vector<String> allKeys(getKeys());
  for (UnsignedInteger i = 0; i < allKeys.size(); ++ i)
    removeKey(allKeys[i]);
  loadDefaultConfiguration();
  loadConfigurationFile();
}

/** Get the list of keys associated to a class */
std::vector<String> ResourceMap::findKeys(const String & substr)
{
  const std::vector<String> allKeys(getKeys());
  std::vector<String> result;
  for (UnsignedInteger i = 0; i < allKeys.size(); ++ i)
  {
    if(allKeys[i].find(substr) != std::string::npos)
      result.push_back(allKeys[i]);
  }
  return result;
}

/* String converter */
String ResourceMap::__repr__() const
{
  // First, build a global map to sort keys
  MapStringType globalMap(mapString_);
  for (MapScalarType::const_iterator it = mapScalar_.begin(); it != mapScalar_.end(); ++it)
    globalMap[it->first] = Get(it->first);
  for (MapUnsignedIntegerType::const_iterator it = mapUnsignedInteger_.begin(); it != mapUnsignedInteger_.end(); ++it)
    globalMap[it->first] = Get(it->first);
  for (MapBoolType::const_iterator it = mapBool_.begin(); it != mapBool_.end(); ++it)
    globalMap[it->first] = Get(it->first);
  OSS oss;
  oss << "ResourceMap={";
  const char * separator = "\n  ";
  for(MapStringType::const_iterator it = globalMap.begin(); it != globalMap.end(); ++it, separator = ",\n  ")
    oss << separator
        << it->first << " => " << it->second;
  oss << "\n}";
  return oss;
}

std::vector<String> ResourceMap::getKeys() const
{
  // Initialize with the string keys
  std::vector<String> keys(getStringKeys());
  // Append the scalar keys
  {
    const std::vector<String> scalarKeys(getScalarKeys());
    keys.insert(keys.end(), scalarKeys.begin(), scalarKeys.end());
  }
  // Append the unsigned integer keys
  {
    const std::vector<String> unsignedIntegerKeys(getUnsignedIntegerKeys());
    keys.insert(keys.end(), unsignedIntegerKeys.begin(), unsignedIntegerKeys.end());
  }
  // Append the bool keys
  {
    const std::vector<String> boolKeys(getBoolKeys());
    keys.insert(keys.end(), boolKeys.begin(), boolKeys.end());
  }
  // Then sort the keys
  std::sort(keys.begin(), keys.end());
  return keys;
}

std::vector<String> ResourceMap::getStringKeys() const
{
  std::vector<String> keys;
  for(MapStringType::const_iterator it = mapString_.begin(); it != mapString_.end(); ++it)
  {
    keys.push_back(it->first);
  }
  return keys;
}

/* return the enum list associated to a key */
std::vector<String> ResourceMap::getStringEnum(const String & key)
{
  const MapStringEnumType::const_iterator it = mapStringEnum_.find(key);
  if (it != mapStringEnum_.end()) return it->second;
  throw InternalException(HERE) << "Key '" << key << "' has no string enum.";
}

std::vector<String> ResourceMap::getBoolKeys() const
{
  std::vector<String> keys;
  for(MapBoolType::const_iterator it = mapBool_.begin(); it != mapBool_.end(); ++it)
  {
    keys.push_back(it->first);
  }
  return keys;
}

std::vector<String> ResourceMap::getScalarKeys() const
{
  std::vector<String> keys;
  for(MapScalarType::const_iterator it = mapScalar_.begin(); it != mapScalar_.end(); ++it)
  {
    keys.push_back(it->first);
  }
  return keys;
}

std::vector<String> ResourceMap::getUnsignedIntegerKeys() const
{
  std::vector<String> keys;
  for(MapUnsignedIntegerType::const_iterator it = mapUnsignedInteger_.begin(); it != mapUnsignedInteger_.end(); ++it)
  {
    keys.push_back(it->first);
  }
  return keys;
}

/*
 * @fn std::ostream & operator <<(std::ostream & os, const ResourceMap & obj)
 * @brief Output stream converter
 * @param os A STL output stream resourceMap
 * @param obj The resourceMap read by \em os
 * @return A reference to \em os
 *
 * Operator << converts the ResourceMap object to an output stream
 * so it is easy to show the content of the resourceMap.
 */
std::ostream & operator <<(std::ostream & os, const MutexLockSingleton<ResourceMap> & obj)
{
  return os << obj.lock().__repr__();
}

OStream & operator <<(OStream & OS, const MutexLockSingleton<ResourceMap> & obj)
{
  return OS << obj.lock().__repr__();
}





END_NAMESPACE_OPENTURNS
