#include "solver.hpp"
#include <filesystem>
#include <iostream>
#include <iomanip>

int main(int argc, char** argv) {
    try {
        if (argc < 2)
            throw std::runtime_error("Usage: solver INSTANCE [--start cold|warm] [--budget-ms 1]");
        bool warm = true;
        Policy policy = Policy::Uncapped;
        for (int i = 2; i < argc; ++i) {
            std::string option = argv[i];
            if (option == "--start" && i + 1 < argc) {
                std::string start = argv[++i];
                if (start != "cold" && start != "warm")
                    throw std::runtime_error("Invalid start");
                warm = start == "warm";
            } else if (option == "--budget-ms" && i + 1 < argc &&
                       std::string(argv[++i]) == "1") {
                policy = Policy::Recover;
            } else {
                throw std::runtime_error("Invalid option");
            }
        }

        SolverCase work(argv[1], std::filesystem::path(argv[1]).stem().string());
        auto call = solve(work, 5, warm, policy);
        const auto& allocation = call.returned();
        std::cout << std::setprecision(17)
                  << "objective " << allocation.objective
                  << "\nelapsed_ms " << call.totalMs
                  << "\niterations " << call.dual.iterations
                  << "\nlate_fallback " << call.lateFallback
                  << "\nrates";
        for (int rate : allocation.rateByUser)
            std::cout << ' ' << (rate + 1);
        std::cout << "\nowners";
        for (int owner : allocation.userByChannel)
            std::cout << ' ' << (owner + 1);
        std::cout << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
