# Builds the JSPI transport demo (needs the Emscripten SDK: source emsdk_env.sh).
#   make -C webgpu/jspi        then   node webgpu/jspi/run.mjs
OUT = ../../build/jspi
FLAGS = -O2 -fwasm-exceptions -sJSPI -sALLOW_MEMORY_GROWTH=1 -sMODULARIZE=1 -sEXPORT_ES6=1 \
  -sEXPORT_NAME=createDemo -sINVOKE_RUN=0 -sENVIRONMENT=web,worker,node \
  -sEXPORTED_RUNTIME_METHODS=callMain

$(OUT)/hook-demo.mjs: hook-demo.cc | $(OUT)
	em++ $(FLAGS) -o $@ $<

$(OUT):
	mkdir -p $@
