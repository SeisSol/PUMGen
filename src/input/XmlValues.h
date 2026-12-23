// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_INPUT_XMLVALUES_H_
#define PUMGEN_SRC_INPUT_XMLVALUES_H_

#include <string>
#include <vector>

#include "tinyxml2/tinyxml2.h"

/**
 * Reading the values of an XML element. A missing attribute and anything which is not a number
 * where one is needed end the program with a message which names the element.
 */
namespace xml {

/**
 * Loads an XML file.
 */
void load(tinyxml2::XMLDocument& doc, const std::string& file);

std::string text(const tinyxml2::XMLElement& element, const char* attribute);
double number(const tinyxml2::XMLElement& element, const char* attribute);
int integer(const tinyxml2::XMLElement& element, const char* attribute);

/**
 * The integers in the text of an element, which are separated by commas.
 */
std::vector<int> integers(const tinyxml2::XMLElement& element);

} // namespace xml

#endif // PUMGEN_SRC_INPUT_XMLVALUES_H_
