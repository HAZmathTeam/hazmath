# The hazmath_py Python package. Called from the CMakeLists.txt of HAZmath for
# "pip install ./python/hazmath_py", after the target hazmath::hazmath is made
enable_language(CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Python COMPONENTS Interpreter Development.Module REQUIRED)

# Detect the installed nanobind package and import it into CMake
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
  OUTPUT_STRIP_TRAILING_WHITESPACE
  OUTPUT_VARIABLE NB_DIR
)
list(APPEND CMAKE_PREFIX_PATH "${NB_DIR}")
find_package(nanobind CONFIG REQUIRED)

nanobind_add_module(_hazmath_py src/hazmath_py.cpp)
target_link_libraries(_hazmath_py PRIVATE hazmath::hazmath)
install(TARGETS _hazmath_py LIBRARY DESTINATION hazmath_py)
