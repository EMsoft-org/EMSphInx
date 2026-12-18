# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
#                                                                     #
# Copyright (c) 2019, De Graef Group, Carnegie Mellon University      #
# All rights reserved.                                                #
#                                                                     #
# Author: William C. Lenthe                                           #
#                                                                     #
# This package is free software; you can redistribute it and/or       #
# modify it under the terms of the GNU General Public License as      #
# published by the Free Software Foundation; either version 2 of the  #
# License, or (at your option) any later version.                     #
#                                                                     #
# This program is distributed in the hope that it will be useful,     #
# but WITHOUT ANY WARRANTY; without even the implied warranty of      #
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the       #
# GNU General Public License for more details.                        #
#                                                                     #
# You should have received a copy of the GNU General Public License   #
# along with this program; if not, check the Free Software Foundation #
# website: <https://www.gnu.org/licenses/old-licenses/gpl-2.0.html>   #
#                                                                     #
#                                                                     #
# Interested in a commercial license? Contact:                        #
#                                                                     #
# Center for Technology Transfer and Enterprise Creation              #
# 4615 Forbes Avenue, Suite 302                                       #
# Pittsburgh, PA 15213                                                #
#                                                                     #
# phone. : 412.268.7393                                               #
# email  : innovation@cmu.edu                                         #
# website: https://www.cmu.edu/cttec/                                 #
#                                                                     #
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

################################
#        add executables       #
################################

# high level tests
add_executable(TestDict   ${CMAKE_CURRENT_LIST_DIR}/dict.cpp      )
add_executable(TestDiag   ${CMAKE_CURRENT_LIST_DIR}/diagram.cpp   )

# tests for include/sht/*
add_executable(TestWigner ${CMAKE_CURRENT_LIST_DIR}/sht/wigner.cpp     )
add_executable(TestSquare ${CMAKE_CURRENT_LIST_DIR}/sht/square_sht.cpp )
add_executable(TestXCorr  ${CMAKE_CURRENT_LIST_DIR}/sht/sht_xcorr.cpp  )

# tests for include/util/*
add_executable(TestBase64 ${CMAKE_CURRENT_LIST_DIR}/util/base64.cpp    )
add_executable(TestLinAlg ${CMAKE_CURRENT_LIST_DIR}/util/linalg.cpp    )
add_executable(TestThread ${CMAKE_CURRENT_LIST_DIR}/util/threadpool.cpp)
add_executable(TestTimer  ${CMAKE_CURRENT_LIST_DIR}/util/timer.cpp     )
add_executable(TestColor  ${CMAKE_CURRENT_LIST_DIR}/util/colorspace.cpp)
add_executable(TestNML    ${CMAKE_CURRENT_LIST_DIR}/util/nml.cpp       )

# tests for include/xtal/*
add_executable(TestRot    ${CMAKE_CURRENT_LIST_DIR}/xtal/rotations.cpp )
add_executable(TestQuat   ${CMAKE_CURRENT_LIST_DIR}/xtal/quaternion.cpp)
add_executable(TestSym    ${CMAKE_CURRENT_LIST_DIR}/xtal/symmetry.cpp  )
add_executable(TestPos    ${CMAKE_CURRENT_LIST_DIR}/xtal/position.cpp  )
add_executable(TestHM     ${CMAKE_CURRENT_LIST_DIR}/xtal/hm.cpp        )

################################
#         dependencies         #
################################

if(${EMSPHINX_BUILD_FFTW})
	# high level tests
	add_dependencies(TestDict   ${FFTW_DEPENDS})
	add_dependencies(TestDiag   ${FFTW_DEPENDS})

	# tests for include/sht/*
	add_dependencies(TestSquare ${FFTW_DEPENDS})
	add_dependencies(TestXCorr  ${FFTW_DEPENDS})
endif()
if(${EMSPHINX_BUILD_HDF5})
	# high level tests
	add_dependencies(TestDict  hdf5)
	add_dependencies(TestDiag  hdf5)

	# tests for include/sht/*
	add_dependencies(TestXCorr hdf5)

	# tests for include/xtal/*
	add_dependencies(TestNML   hdf5)
endif()

if(${BuildMiniZ})
	add_dependencies(TestDiag miniz)
endif()

################################
#           linking            #
################################

# high level tests
target_link_libraries(TestDict   ${FFTW_LIBRARIES} ${HDF5_LIBRARIES})
target_link_libraries(TestDiag   ${FFTW_LIBRARIES} ${HDF5_LIBRARIES})

# include/sht/*
target_link_libraries(TestSquare ${FFTW_LIBRARIES})
target_link_libraries(TestXCorr  ${FFTW_LIBRARIES} ${HDF5_LIBRARIES})

# include/util/*
target_link_libraries(TestNML                      ${HDF5_LIBRARIES})


################################
#          GPU backend         #
################################

# validates the GPU math against the CPU implementation on the host (no GPU required)
add_executable(TestGpuMath ${CMAKE_CURRENT_LIST_DIR}/gpu/xcorr_math.cpp)
target_link_libraries(TestGpuMath ${FFTW_LIBRARIES})
if(${EMSPHINX_BUILD_FFTW})
	add_dependencies(TestGpuMath ${FFTW_DEPENDS})
endif()

# checks the batched (GPU) indexing orchestration against Indexer::indexImage using a host emulation of the engine (no GPU required)
add_executable(TestGpuBatch ${CMAKE_CURRENT_LIST_DIR}/gpu/batch_indexer.cpp)
target_link_libraries(TestGpuBatch ${FFTW_LIBRARIES} ${HDF5_LIBRARIES})
if(${EMSPHINX_BUILD_FFTW})
	add_dependencies(TestGpuBatch ${FFTW_DEPENDS})
endif()
if(${EMSPHINX_BUILD_HDF5})
	add_dependencies(TestGpuBatch hdf5)
endif()

# IndexEBSD on the host emulation of the GPU engine: the GPU indexing path (and, with float FFTW,
# --gpu-float) end to end without a GPU
add_executable(IndexEBSDHostGpu ${CMAKE_CURRENT_LIST_DIR}/gpu/host_index_ebsd.cpp)
target_include_directories(IndexEBSDHostGpu PRIVATE ${CMAKE_CURRENT_LIST_DIR}/gpu)
target_link_libraries(IndexEBSDHostGpu ${FFTW_LIBRARIES} ${HDF5_LIBRARIES})
if(${EMSPHINX_BUILD_FFTW})
	add_dependencies(IndexEBSDHostGpu ${FFTW_DEPENDS})
endif()
if(${EMSPHINX_BUILD_HDF5})
	add_dependencies(IndexEBSDHostGpu hdf5)
endif()

# end to end comparison of the CUDA engine against the CPU correlators (requires a GPU, exits 77 when none is present)
if(EMSPHINX_BUILD_CUDA)
	add_executable(TestGpuXCorr ${CMAKE_CURRENT_LIST_DIR}/gpu/xcorr_gpu.cpp)
	target_link_libraries(TestGpuXCorr ${FFTW_LIBRARIES} emsphinx_gpu)
	if(${EMSPHINX_BUILD_FFTW})
		add_dependencies(TestGpuXCorr ${FFTW_DEPENDS})
	endif()
endif()

################################
#      regression testing      #
################################

# simulate an EDAX style scan (.up1 + .ang ground truth + namelist) from an SHT master pattern
add_executable(MakeTestScan ${CMAKE_CURRENT_LIST_DIR}/regress/make_scan.cpp)
target_link_libraries(MakeTestScan ${FFTW_LIBRARIES} ${HDF5_LIBRARIES})

# symmetry aware point by point comparison of two orientation maps
add_executable(CompareMaps ${CMAKE_CURRENT_LIST_DIR}/regress/compare_maps.cpp)
target_link_libraries(CompareMaps ${HDF5_LIBRARIES})

if(${EMSPHINX_BUILD_FFTW})
	add_dependencies(MakeTestScan ${FFTW_DEPENDS})
endif()
if(${EMSPHINX_BUILD_HDF5})
	add_dependencies(MakeTestScan hdf5)
	add_dependencies(CompareMaps  hdf5)
endif()
