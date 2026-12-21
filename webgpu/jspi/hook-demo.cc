// Demonstrates the in-process transport proposed in doc/WebGPU.md: C++
// compiled to WebAssembly calls an asynchronous JavaScript function (which
// would run the WebGPU kernels) and waits for it, using JSPI (JavaScript
// Promise Integration, -sJSPI), in a build that also uses WebAssembly
// exceptions (-fwasm-exceptions), as xrate's does.
//
// The JavaScript side provides Module.xrateEmissions (jobText, count), which
// returns a Promise of a Float32Array of 'count' values.

#include <emscripten.h>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

// Suspends WebAssembly until the promise resolves; the values are then
// copied into 'out' (HEAPF32 is re-read after the await, since memory may
// have grown meanwhile).
EM_ASYNC_JS(int, xrate_js_emissions, (const char* job, int job_len, float* out, int count), {
  const values = await Module.xrateEmissions(UTF8ToString(job, job_len), count);
  HEAPF32.set(values.subarray(0, count), out >> 2);
  return values.length;
});

static double emissions_sum (int count)
{
  std::vector<float> out (count);
  std::string job = "{\"format\":\"xrate-emission-job\",\"count\":" + std::to_string (count) + "}";
  // grow the heap while JavaScript is busy, to check the copy above
  std::vector<std::vector<char> > ballast;
  const int got = xrate_js_emissions (job.data(), (int) job.size(), out.data(), count);
  for (int i = 0; i < 64; ++i) ballast.emplace_back (1 << 20);
  if (got != count)
    throw std::runtime_error ("JavaScript returned " + std::to_string (got) + " values, expected " + std::to_string (count));
  double sum = 0;
  for (float v : out) sum += v;
  return sum;
}

int main (int argc, char** argv)
{
  const int count = argc > 1 ? std::stoi (argv[1]) : 1000;
  try
    {
      printf ("sum of %d values: %g\n", count, emissions_sum (count));
      emissions_sum (count + 1);   // the JavaScript side returns too few values: throws
    }
  catch (const std::exception& e)
    {
      printf ("caught C++ exception after resuming: %s\n", e.what());
    }
  return 0;
}
