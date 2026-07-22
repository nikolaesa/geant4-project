cmake_minimum_required(VERSION 3.16)
project(perovskite_space_radiation LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(WITH_GEANT4_UIVIS "Build Geant4 UI and visualisation" ON)

if(WITH_GEANT4_UIVIS)
  find_package(Geant4 REQUIRED ui_all vis_all)
else()
  find_package(Geant4 REQUIRED)
endif()
find_package(nlohmann_json REQUIRED)

include(${Geant4_USE_FILE})

file(GLOB SOURCES CONFIGURE_DEPENDS src/*.cc)
file(GLOB HEADERS CONFIGURE_DEPENDS include/*.hh)
add_executable(perovskite-sim app/main.cc ${SOURCES} ${HEADERS})
target_include_directories(perovskite-sim PRIVATE include)
target_link_libraries(perovskite-sim PRIVATE ${Geant4_LIBRARIES} nlohmann_json::nlohmann_json)
if(WITH_GEANT4_UIVIS)
  target_compile_definitions(perovskite-sim PRIVATE PEROVSKITE_USE_UIVIS=1)
endif()

include(CTest)
if(BUILD_TESTING)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  add_test(NAME config_validation
    COMMAND ${Python3_EXECUTABLE} -m pytest -q ${PROJECT_SOURCE_DIR}/tests)
  set_tests_properties(config_validation PROPERTIES
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
endif()
