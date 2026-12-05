# -----------------------------------------------------------------------------
# kfbase_newtonian_opt: the Newtonian optimizer library.
#
# NLopt is an OPTIONAL dependency. When it is found, the alternative
# constrained-optimization backends (SLSQP, COBYLA, AUGLAG+LBFGS) become
# available through Optimizer::setAlgorithm(); when it is not found, the library
# is built without them and setAlgorithm() silently falls back to the built-in
# Newton method. The default behaviour (Newton) never depends on NLopt, so an
# absent NLopt can never change the numerical results of a fit.
#
# IMPORTANT: the dependency is PRIVATE.
#   * Optimizer.hpp mentions no NLopt type at all (the class definition is
#     token-identical with and without NLopt), so nothing in the public headers
#     needs the NLopt include directories;
#   * a PUBLIC link plus a PUBLIC compile definition would force every consumer
#     of the installed kfbase package (KFCmd, the user projects) to have NLopt
#     available at configure time, which would break their builds on machines
#     where NLopt is not installed.
# -----------------------------------------------------------------------------
file(GLOB HEADERS CONFIGURE_DEPENDS
  ${CMAKE_CURRENT_SOURCE_DIR}/include/kfbase/newtonian_opt/*.hpp)
file(GLOB SOURCES CONFIGURE_DEPENDS
  ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp)

add_library(kfbase_newtonian_opt SHARED ${SOURCES})
add_library(kfbase::newtonian_opt ALIAS kfbase_newtonian_opt)
target_include_directories(kfbase_newtonian_opt
  PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_link_libraries(kfbase_newtonian_opt PUBLIC Eigen3::Eigen)
set_target_properties(kfbase_newtonian_opt
  PROPERTIES
  PUBLIC_HEADER "${HEADERS}")

# -----------------------------------------------------------------------------
# Optional NLopt. Two ways of consuming it are supported, because the
# distributed packages differ: the modern config exports the imported target
# NLopt::nlopt, while older ones only set NLOPT_LIBRARIES/NLOPT_INCLUDE_DIRS.
# -----------------------------------------------------------------------------
find_package(NLopt QUIET)
if(NLopt_FOUND)
  if(TARGET NLopt::nlopt)
    target_link_libraries(kfbase_newtonian_opt PRIVATE NLopt::nlopt)
  else()
    target_include_directories(kfbase_newtonian_opt PRIVATE ${NLOPT_INCLUDE_DIRS})
    target_link_libraries(kfbase_newtonian_opt PRIVATE ${NLOPT_LIBRARIES})
  endif()
  target_compile_definitions(kfbase_newtonian_opt PRIVATE KFBASE_HAVE_NLOPT=1)
  message(STATUS "kfbase: NLopt found, alternative optimizers enabled")
else()
  message(STATUS "kfbase: NLopt NOT found, only the built-in Newton optimizer is available")
endif()

install(TARGETS kfbase_newtonian_opt
  EXPORT kfbaseTargets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/kfbase/newtonian_opt)
