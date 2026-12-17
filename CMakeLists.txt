cmake_minimum_required(VERSION 3.16)
project(full_v2)

find_package(Geant4 REQUIRED ui_all vis_all)
find_package(Python3 REQUIRED COMPONENTS Interpreter)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Regenerate (and validate) include/GeometryParameters.hh from config/models/full.json
add_custom_target(generate_geometry
    COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/config/generate_geometry_header.py
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    COMMENT "Generating and validating geometry header"
    VERBATIM)

file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
add_executable(full main.cc ${sources})
add_dependencies(full generate_geometry)
target_include_directories(full PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(full PRIVATE ${Geant4_LIBRARIES})
target_include_directories(full SYSTEM PRIVATE ${Geant4_INCLUDE_DIRS})

file(GLOB macros ${PROJECT_SOURCE_DIR}/macros/*.mac)
foreach(m ${macros})
    get_filename_component(mname ${m} NAME)
    configure_file(${m} ${PROJECT_BINARY_DIR}/macros/${mname} COPYONLY)
endforeach()
configure_file(${PROJECT_SOURCE_DIR}/macros/vis.mac ${PROJECT_BINARY_DIR}/vis.mac COPYONLY)
configure_file(${PROJECT_SOURCE_DIR}/macros/init_vis.mac ${PROJECT_BINARY_DIR}/init_vis.mac COPYONLY)
