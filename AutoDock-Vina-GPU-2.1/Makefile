# Need to be modified according to different users
WORK_DIR=$(shell pwd)
BOOST_LIB_PATH=/usr
OPENCL_LIB_PATH=/usr
# -DOPENCL_2_0 selects this project's own API path. CL_TARGET_OPENCL_VERSION is a
# Khronos header macro: left undefined the headers warn and default to 300, so it is
# set to the value they were already choosing. commonMacros.h keeps
# CL_USE_DEPRECATED_OPENCL_3_0_APIS, which is what clCreateCommandQueue needs.
OPENCL_VERSION=-DOPENCL_2_0 -DCL_TARGET_OPENCL_VERSION=300
GPU_PLATFORM=-DNVIDIA_PLATFORM
DOCKING_BOX_SIZE=-DMEDIUM_BOX

# Should not be modified
CC=/usr/bin/g++
BOOST_INC_PATH=-I$(BOOST_LIB_PATH)/include
VINA_GPU_INC_PATH=-I$(WORK_DIR)/lib -I$(WORK_DIR)/OpenCL/inc 
OPENCL_INC_PATH=-I$(OPENCL_LIB_PATH)/include
LIB1=-lboost_program_options -lboost_filesystem -lboost_thread -lOpenCL
LIB2=-lstdc++ -lstdc++fs
LIB3=-lm -lpthread
LIB_PATH=-L/usr/lib/x86_64-linux-gnu -Wl,-rpath,/usr/lib/x86_64-linux-gnu
SRC=./lib/*.cpp ./OpenCL/src/wrapcl.cpp
MACRO=$(OPENCL_VERSION) $(GPU_PLATFORM) $(DOCKING_BOX_SIZE) -DBOOST_TIMER_ENABLE_DEPRECATED #-DDISPLAY_SUCCESS -DDISPLAY_ADDITION_INFO
all:out
out:./main/main.cpp
	$(CC) -o AutoDock-Vina-GPU-2-1 $(BOOST_INC_PATH) $(VINA_GPU_INC_PATH) $(OPENCL_INC_PATH) ./main/main.cpp -O3 $(SRC) $(LIB1) $(LIB2) $(LIB3) $(LIB_PATH) $(MACRO) $(OPTION) -DNDEBUG 
source:./main/main.cpp
	$(CC) -o AutoDock-Vina-GPU-2-1 $(BOOST_INC_PATH) $(VINA_GPU_INC_PATH) $(OPENCL_INC_PATH) ./main/main.cpp -O3 $(SRC) $(LIB1) $(LIB2) $(LIB3) $(LIB_PATH) $(MACRO) $(OPTION) -DNDEBUG -DBUILD_KERNEL_FROM_SOURCE 
debug:./main/main.cpp
	$(CC) -o AutoDock-Vina-GPU-2-1 $(BOOST_INC_PATH) $(VINA_GPU_INC_PATH) $(OPENCL_INC_PATH) ./main/main.cpp -g $(SRC) $(LIB1) $(LIB2) $(LIB3) $(LIB_PATH) $(MACRO) $(OPTION) -DBUILD_KERNEL_FROM_SOURCE 
test_tether_grad:./OpenCL/src/tether_grad_cl_test.cpp ./OpenCL/src/wrapcl.cpp ./OpenCL/src/kernels/*.cl ./OpenCL/inc/*.h
	$(CC) -o test_tether_grad $(VINA_GPU_INC_PATH) $(OPENCL_INC_PATH) ./OpenCL/src/tether_grad_cl_test.cpp ./OpenCL/src/wrapcl.cpp -O2 -lOpenCL $(LIB2) $(LIB3) $(LIB_PATH) $(MACRO) $(OPTION)
clean:
	rm -f AutoDock-Vina-GPU-2-1 test_tether_grad
