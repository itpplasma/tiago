cmake_minimum_required(VERSION 3.24)
project(TiagoCodegen LANGUAGES Fortran)
# Optional development tool; ordinary TIAGO builds use checked-in sources.
set(FORTSYM_BUILD "" CACHE PATH "Built fortsym tree with include/ and lib/")
find_library(FORTSYM_LIBRARY fortsym PATHS "${FORTSYM_BUILD}/lib" REQUIRED
    NO_DEFAULT_PATH)
add_executable(gen_mse gen_mse.f90)
target_include_directories(gen_mse PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_mse PRIVATE "${FORTSYM_LIBRARY}")
add_executable(gen_kinetic gen_kinetic.f90)
target_include_directories(gen_kinetic PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_kinetic PRIVATE "${FORTSYM_LIBRARY}")
add_executable(gen_profile_kernels gen_profile_kernels.f90)
target_include_directories(gen_profile_kernels PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_profile_kernels PRIVATE "${FORTSYM_LIBRARY}")
add_executable(gen_recorded gen_recorded.f90)
target_include_directories(gen_recorded PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_recorded PRIVATE "${FORTSYM_LIBRARY}")
add_executable(gen_thomson gen_thomson.f90)
target_include_directories(gen_thomson PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_thomson PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_magnetics gen_magnetics.f90)
target_include_directories(gen_magnetics PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_magnetics PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_digitizer gen_digitizer.f90)
target_include_directories(gen_digitizer PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_digitizer PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_ece gen_ece.f90)
target_include_directories(gen_ece PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_ece PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_cxrs gen_cxrs.f90)
target_include_directories(gen_cxrs PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_cxrs PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_interferometer gen_interferometer.f90)
target_include_directories(gen_interferometer PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_interferometer PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_ece_transfer gen_ece_transfer.f90)
target_include_directories(gen_ece_transfer PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_ece_transfer PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_ece_geometry gen_ece_geometry.f90)
target_include_directories(gen_ece_geometry PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_ece_geometry PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_ece_opacity gen_ece_opacity.f90)
target_include_directories(gen_ece_opacity PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_ece_opacity PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_ece_recorded gen_ece_recorded.f90)
target_include_directories(gen_ece_recorded PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_ece_recorded PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_edge_probe gen_edge_probe.f90)
target_include_directories(gen_edge_probe PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_edge_probe PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_robust_signals gen_robust_signals.f90)
target_include_directories(gen_robust_signals PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_robust_signals PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_wall gen_wall.f90)
target_include_directories(gen_wall PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_wall PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_magnetic_pickup gen_magnetic_pickup.f90)
target_include_directories(gen_magnetic_pickup PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_magnetic_pickup PRIVATE "${FORTSYM_LIBRARY}")
add_executable(gen_harmonic_lockin gen_harmonic_lockin.f90)
target_include_directories(gen_harmonic_lockin PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_harmonic_lockin PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_nonthermal gen_nonthermal.f90)
target_include_directories(gen_nonthermal PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_nonthermal PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_islands gen_islands.f90)
target_include_directories(gen_islands PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_islands PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_field_line gen_field_line.f90)
target_include_directories(gen_field_line PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_field_line PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_soft_xray gen_soft_xray.f90)
target_include_directories(gen_soft_xray PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_soft_xray PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_doppler_reflectometry gen_doppler_reflectometry.f90)
target_include_directories(gen_doppler_reflectometry PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_doppler_reflectometry PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_beam_atomic gen_beam_atomic.f90)
target_include_directories(gen_beam_atomic PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_beam_atomic PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_fast_ion gen_fast_ion.f90)
target_include_directories(gen_fast_ion PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_fast_ion PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_reflectometry gen_reflectometry.f90)
target_include_directories(gen_reflectometry PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_reflectometry PRIVATE "${FORTSYM_LIBRARY}")

add_executable(gen_axisym_green gen_axisym_green.f90)
target_include_directories(gen_axisym_green PRIVATE "${FORTSYM_BUILD}/include")
target_link_libraries(gen_axisym_green PRIVATE "${FORTSYM_LIBRARY}")
