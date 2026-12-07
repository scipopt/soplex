/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                           */
/*                  This file is part of the class library                   */
/*       SoPlex --- the Sequential object-oriented simPlex.                  */
/*                                                                           */
/*  Copyright (c) 1996-2026 Zuse Institute Berlin (ZIB)                      */
/*                                                                           */
/*  Licensed under the Apache License, Version 2.0 (the "License");          */
/*  you may not use this file except in compliance with the License.         */
/*  You may obtain a copy of the License at                                  */
/*                                                                           */
/*      http://www.apache.org/licenses/LICENSE-2.0                           */
/*                                                                           */
/*  Unless required by applicable law or agreed to in writing, software      */
/*  distributed under the License is distributed on an "AS IS" BASIS,        */
/*  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. */
/*  See the License for the specific language governing permissions and      */
/*  limitations under the License.                                           */
/*                                                                           */
/*  You should have received a copy of the Apache-2.0 license                */
/*  along with SoPlex; see the file LICENSE. If not email to soplex@zib.de.  */
/*                                                                           */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

/**@file  soplex_export.h
 * @brief Symbol export attributes.
 */
#ifndef _SOPLEX_EXPORT_H_
#define _SOPLEX_EXPORT_H_

#ifndef SOPLEX_NO_CONFIG_HEADER
#include "soplex/config.h"
#endif

/*
 * When building a static lib, a user may define SOPLEX_EXPORT, SOPLEX_EXPORT_TEMPLATE
 * and/or SOPLEX_EXPORT_TEMPLATE_CLASS beforehand.
 * MSVC exports template at definition since its export attribute forces instantiation.
 */
#ifdef _MSC_VER
#ifdef SOPLEX_STATIC_LIB
#ifndef SOPLEX_EXPORT
#define SOPLEX_EXPORT
#endif
#ifndef SOPLEX_EXPORT_TEMPLATE
#define SOPLEX_EXPORT_TEMPLATE
#endif
#elif defined(SOPLEX_BUILD_SHARED_LIB)
#define SOPLEX_EXPORT __declspec(dllexport)
#define SOPLEX_EXPORT_TEMPLATE
#else
#define SOPLEX_EXPORT __declspec(dllimport)
#define SOPLEX_EXPORT_TEMPLATE __declspec(dllimport)
#endif
#ifndef SOPLEX_EXPORT_TEMPLATE_CLASS
#define SOPLEX_EXPORT_TEMPLATE_CLASS
#endif
#else
#ifdef SOPLEX_STATIC_LIB
#ifndef SOPLEX_EXPORT
#define SOPLEX_EXPORT
#endif
#ifndef SOPLEX_EXPORT_TEMPLATE
#define SOPLEX_EXPORT_TEMPLATE
#endif
#ifndef SOPLEX_EXPORT_TEMPLATE_CLASS
#define SOPLEX_EXPORT_TEMPLATE_CLASS
#endif
#else
#define SOPLEX_EXPORT __attribute__((visibility("default")))
#ifdef __clang__
#define SOPLEX_EXPORT_TEMPLATE __attribute__((visibility("default")))
#define SOPLEX_EXPORT_TEMPLATE_CLASS
#else
#define SOPLEX_EXPORT_TEMPLATE
#define SOPLEX_EXPORT_TEMPLATE_CLASS __attribute__((visibility("default")))
#endif
#endif
#endif

#endif // _SOPLEX_EXPORT_H_
