// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "XmlValues.h"

#include <cmath>
#include <cstdlib>
#include <limits>
#include <sstream>

#include "utils/logger.h"

namespace {

bool isBlank(const std::string& text) {
  return text.find_first_not_of(" \t\r\n") == std::string::npos;
}

double toNumber(const std::string& text, const tinyxml2::XMLElement& element) {
  char* end = nullptr;
  const double value = std::strtod(text.c_str(), &end);
  if (end == text.c_str() || !isBlank(end)) {
    logError() << "The XML element" << element.Name() << "in line" << element.GetLineNum()
               << "needs a number instead of" << text;
  }
  return value;
}

int toInteger(const std::string& text, const tinyxml2::XMLElement& element) {
  const double value = toNumber(text, element);
  if (std::trunc(value) != value || std::abs(value) > std::numeric_limits<int>::max()) {
    logError() << "The XML element" << element.Name() << "in line" << element.GetLineNum()
               << "needs an integer instead of" << text;
  }
  return static_cast<int>(value);
}

} // namespace

namespace xml {

void load(tinyxml2::XMLDocument& doc, const std::string& file) {
  if (doc.LoadFile(file.c_str()) != tinyxml2::XML_SUCCESS) {
    logError() << utils::nospace << "Unable to open or to parse file " << file << ": "
               << doc.ErrorStr();
  }
}

std::string text(const tinyxml2::XMLElement& element, const char* attribute) {
  const char* value = element.Attribute(attribute);
  if (value == nullptr) {
    logError() << "The XML element" << element.Name() << "in line" << element.GetLineNum()
               << "has no attribute" << attribute;
    return "";
  }
  return value;
}

double number(const tinyxml2::XMLElement& element, const char* attribute) {
  return toNumber(text(element, attribute), element);
}

int integer(const tinyxml2::XMLElement& element, const char* attribute) {
  return toInteger(text(element, attribute), element);
}

std::vector<int> integers(const tinyxml2::XMLElement& element) {
  std::vector<int> values;
  const char* content = element.GetText();
  std::istringstream list(content == nullptr ? "" : content);
  std::string item;
  while (std::getline(list, item, ',')) {
    if (!isBlank(item)) {
      values.push_back(toInteger(item, element));
    }
  }
  return values;
}

} // namespace xml
