Dual descent for channel allocation

C++ implementation for channel allocation without minimum user-rate requirements, with zero-price or warm initialization and one-vector primal recovery. The returned allocation retains the better of recovery and greedy. The 800 text instances cover 20, 30, 40 and 50 users, with 100 original and 100 paired higher-variation instances per size.

Compile and run

The target build is Windows with GCC 9.2 and C++17. From PowerShell, with g++ on PATH:

g++ -std=c++17 -O3 -DNDEBUG -pthread -fno-fast-math -ffp-contract=off src/main.cpp src/evaluator.cpp src/warm.cpp src/primal.cpp src/io.cpp -static "-Wl,--stack,8388608" -o solver.exe
./solver.exe instances/easy_u20_001.txt
./solver.exe instances/easy_u20_001.txt --start cold
./solver.exe instances/easy_u20_001.txt --start warm --budget-ms 1

Warm initialization without a time budget is the default. Only the studied 1 ms budget is accepted: update and selection cutoffs are 0.90 and 0.95 ms; an observed final overrun returns greedy. Periodic checks and an uninterrupted initial evaluation mean this is not a hard real-time guarantee.

Output gives the objective, elapsed milliseconds, accepted update count, late-fallback indicator, selected rate index for each user, and owner of each channel. Output indices are 1-based; zero denotes no rate or an unused channel. The objective is the sum of user weight times selected rate for each assigned channel.

Elapsed time includes greedy, warm initialization when enabled, dual evaluation/updates, recovery and incumbent selection. Input reading, persistent preparation and output are excluded. A single invocation is not a reproduction of repeated-run paper timing statistics. See FORMAT.txt for inputs; instances.tsv identifies the paired cases.

Code and documentation: MIT (LICENSE-CODE.txt); instance files and index: CC BY 4.0 (DATA-LICENSE.txt), Tao Deng.

Source files
------------
src/main.cpp      Command-line options and solution output.
src/solver.hpp    Cold/warm solve sequence, one-vector recovery and deadline fallback.
src/evaluator.cpp Dual evaluation, single-channel price updates and reused computations.
src/backend.hpp   Evaluator context and solve interface.
src/warm.cpp      Prepared greedy allocation and warm-price initialization.
src/warm.hpp      Warm-initializer interface and configuration.
src/primal.cpp    Feasible allocation for selected user rates.
src/da.hpp        Instance, allocation, solver options and dual-state types.
src/io.cpp        Numeric-only instance reader and input checks.
src/timer.hpp     High-resolution elapsed-time clock.
src/profile.hpp   Disabled profiling macro used by the release build.
