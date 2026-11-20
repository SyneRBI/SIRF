
#========================================================================
# Author: Richard Brown, Kris Thielemans
# Copyright 2016 - 2024 University College London
# Copyright 2016 - 2020 Science Technology Facilities Council
#
#  Licensed under the Apache License, Version 2.0 (the "License");
#  you may not use this file except in compliance with the License.
#  You may obtain a copy of the License at
#
#         http://www.apache.org/licenses/LICENSE-2.0.txt
#
#  Unless required by applicable law or agreed to in writing, software
#  distributed under the License is distributed on an "AS IS" BASIS,
#  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
#  See the License for the specific language governing permissions and
#  limitations under the License.
#
#=========================================================================

# a macro to set properties of a test target to use the
# data in the source dir, as opposed to the installed one
# (which might not exist or be out of date)
macro(add_SIRF_DATA_PATH test_target)
 set_tests_properties(${test_target}
     PROPERTIES ENVIRONMENT "SIRF_DATA_PATH=${PROJECT_SOURCE_DIR}/data")
endmacro()

ADD_SUBDIRECTORY(iUtilities)
#ADD_SUBDIRECTORY(common)


##########################################################################
#                              Gadgetron                                 #
##########################################################################
if (DISABLE_Gadgetron)
  message(STATUS "Gadgetron support disabled.")
else()
  find_package(ISMRMRD 1.4.2 REQUIRED)
  # Add ISMRMRD to search path for FFTW3
  set(CMAKE_MODULE_PATH "${CMAKE_MODULE_PATH};${ISMRMRD_DIR}")
  find_package(FFTW3 COMPONENTS single double threads REQUIRED)
  ADD_SUBDIRECTORY(xGadgetron)
  set(SIRF_BUILT_WITH_ISMRMRD TRUE PARENT_SCOPE)
  set(ISMRMRD_VERSION ${ISMRMRD_VERSION} PARENT_SCOPE)
endif()


##########################################################################
#                                 STIR                                   #
##########################################################################
option(DISABLE_STIR "Disable building the SIRF interface to STIR" OFF)
if (DISABLE_STIR)
  message(STATUS "STIR support disabled.")
  set(NiftyPET_BOOL_STR "0" PARENT_SCOPE)
  set(Parallelproj_BOOL_STR "0" PARENT_SCOPE)
  set(STIR_WITH_CUDA_BOOL_STR "0" PARENT_SCOPE)
else()
  find_package(STIR 6.3 REQUIRED)
  message(STATUS "STIR version found: ${STIR_VERSION}")
  #if (STIR_VERSION  VERSION_LESS 5.1.0)
  #  # Note: we support both version 5 and 6, so cannot put the version in the find_package statement
  #  message(FATAL_ERROR "SIRF requires STIR version at least 5.1.0")
  #endif()
  if (STIR_WITH_NiftyPET_PROJECTOR)
    set(NiftyPET_BOOL_STR "1")
  	message(STATUS "STIR was built with NiftyPET, GPU projectors will be enabled.")
    if(${CMAKE_VERSION} VERSION_LESS "3.12.0")
      add_definitions(-DSTIR_WITH_NiftyPET_PROJECTOR)
    else()
      add_compile_definitions(STIR_WITH_NiftyPET_PROJECTOR)
    endif()
  else()
    MESSAGE(STATUS "STIR not built with NiftyPET.")
    set(NiftyPET_BOOL_STR "0")
  endif()
  if (STIR_WITH_Parallelproj_PROJECTOR)
    set(Parallelproj_BOOL_STR "1")
  	message(STATUS "STIR was built with Parallelproj, parallelproj projectors will be enabled.")
  else()
    MESSAGE(STATUS "STIR not built with Parallelproj.")
    set(Parallelproj_BOOL_STR "0")
  endif()
  if (STIR_WITH_CUDA)
    set(STIR_WITH_CUDA_BOOL_STR "1")
        message(STATUS "STIR was built with CUDA, corresponding functionality will be enabled.")
  else()
    MESSAGE(STATUS "STIR not built with CUDA.")
    set(STIR_WITH_CUDA_BOOL_STR "0")
  endif()
  ADD_SUBDIRECTORY(xSTIR)
  set(SIRF_BUILT_WITH_STIR TRUE PARENT_SCOPE)
  set(STIR_VERSION ${STIR_VERSION} PARENT_SCOPE)
endif()
set(NiftyPET_BOOL_STR ${NiftyPET_BOOL_STR} PARENT_SCOPE)
set(Parallelproj_BOOL_STR ${Parallelproj_BOOL_STR} PARENT_SCOPE)
set (STIR_WITH_CUDA_BOOL_STR ${STIR_WITH_CUDA_BOOL_STR} PARENT_SCOPE)


##########################################################################
#                             Registration                               #
##########################################################################
option(DISABLE_Registration "Disable building the SIRF registration package" OFF)
if (DISABLE_Registration)
  message(STATUS "Registration support disabled.")
  set(SPM_BOOL_STR "0" PARENT_SCOPE)
  set(SIRF_BUILT_WITH_REGISTRATION False PARENT_SCOPE)
else()
  FIND_PACKAGE(NIFTYREG 1.5.61 REQUIRED)
  # conda-forge's NiftyReg config sets NIFTYREG_LIBRARY_DIRS to the feedstock's
  # build-environment path (e.g. D:/bld/niftyreg_.../Library/lib) which does not
  # exist on the build host. The niftyreg import libs (and their deps, e.g. zlib
  # as 'z') live in the package prefix; CMAKE_PREFIX_PATH is a list, so build the
  # lib dirs per element (a single "${CMAKE_PREFIX_PATH}/lib" would be malformed).
  set(_niftyreg_prefix_libs)
  foreach(_p IN LISTS CMAKE_PREFIX_PATH)
    list(APPEND _niftyreg_prefix_libs "${_p}/Library/lib" "${_p}/lib")
  endforeach()
  set(NIFTYREG_LIBRARY_DIRS ${_niftyreg_prefix_libs} ${NIFTYREG_LIBRARY_DIRS})
  # NIFTYREG
  FOREACH(NR_lib ${NIFTYREG_LIBRARIES})
    set(_nr_names ${NR_lib})
    if(NR_lib STREQUAL "z")
      # conda-forge / Windows ship zlib as zlib(.lib), not z(.lib)
      list(APPEND _nr_names zlib zlibstatic zlibshared)
    endif()
    find_library(${NR_lib}_full_path ${_nr_names} "${NIFTYREG_LIBRARY_DIRS}")
    if(NOT ${NR_lib}_full_path)
      message(FATAL_ERROR "${NR_lib} not found")
    endif()
    SET(NR_libs_full_path "${NR_libs_full_path};${${NR_lib}_full_path}")
  ENDFOREACH()
  # If niftyreg was bulit with OpenMP
  if (NIFTYREG_BUILT_WITH_OPENMP)
    find_package(OpenMP REQUIRED)
    if (OpenMP_CXX_FOUND)
      SET(NR_libs_full_path "${NR_libs_full_path};OpenMP::OpenMP_CXX")
    endif()
  endif()
  # If niftyreg was bulit with CUDA
  if (NIFTYREG_BUILT_WITH_CUDA)
    find_package(CUDA REQUIRED)
    SET(NR_libs_full_path "${NR_libs_full_path};${CUDA_CUDA_LIBRARY};${CUDA_CUDART_LIBRARY}")
  endif()
  ADD_SUBDIRECTORY(Registration)
  set(SPM_BOOL_STR ${SPM_BOOL_STR} PARENT_SCOPE)
  set(SIRF_BUILT_WITH_REGISTRATION TRUE PARENT_SCOPE)
endif()

##########################################################################
#                             Synergistic                                #
##########################################################################
# Synergistic code currently only works if STIR (with ITK), ISMRMRD and Registration are built
option(DISABLE_Synergistic "Disable building the synergistic code" OFF)
if (DISABLE_Synergistic)
  message(STATUS "Synergistic code disabled.")
else()
  if ((NOT DISABLE_STIR) AND (NOT DISABLE_Gadgetron) AND (NOT DISABLE_Registration) AND "${STIR_BUILT_WITH_ITK}")
    MESSAGE(STATUS "Registration, ISMRMRD and STIR (with ITK) have been built. Building synergistic code.")
    ADD_SUBDIRECTORY(Synergistic)
  else()
    MESSAGE(STATUS "One or more of the following components are missing: Registration, ISMRMRD and STIR (with ITK). Synergistic code will not be built.")
    if (DISABLE_STIR)
      MESSAGE(STATUS "STIR missing.")
    elseif(NOT STIR_BUILT_WITH_ITK)
      MESSAGE(STATUS "STIR not built with ITK.")
    endif()
    if (DISABLE_Gadgetron)
      MESSAGE(STATUS "ISMRMRD missing.")
    endif()
    if (DISABLE_Registration)
      MESSAGE(STATUS "Registration missing.")
    endif()
  endif()
endif()

ADD_SUBDIRECTORY(common)
ADD_SUBDIRECTORY(torch)
