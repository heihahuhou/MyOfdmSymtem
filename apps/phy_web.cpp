// apps/phy_web.cpp
// Entry point for the PHYSim web dashboard.
#include "phy/web/http_server.h"

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <string>
#include <thread>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#else
#include <csignal>
#endif

namespace {

std::atomic<bool> g_stop_requested{false};

#ifdef _WIN32
BOOL WINAPI consoleCtrlHandler(DWORD type) {
  switch (type) {
    case CTRL_C_EVENT:
    case CTRL_BREAK_EVENT:
    case CTRL_CLOSE_EVENT:
      g_stop_requested.store(true);
      return TRUE;
    default:
      return FALSE;
  }
}
#else
void signalHandler(int /*signum*/) { g_stop_requested.store(true); }
#endif

void installStopHandlers() {
#ifdef _WIN32
  ::SetConsoleCtrlHandler(consoleCtrlHandler, TRUE);
#else
  std::signal(SIGINT, signalHandler);
  std::signal(SIGTERM, signalHandler);
#endif
}

struct Options {
  int port = 8080;
  std::string web_root = "web";
};

enum class ParseResult { Ok, Help, Error };

void printUsage(std::ostream& out) {
  out << "Usage: phy_web [--port <n>] [--web-root <dir>]\n"
      << "  --port      TCP port to listen on (default: 8080)\n"
      << "  --web-root  directory containing index.html/app.js/style.css "
         "(default: web)\n"
      << "  -h, --help  show this help\n";
}

ParseResult parseArgs(int argc, char** argv, Options& options) {
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "-h" || arg == "--help") {
      return ParseResult::Help;
    }
    if (arg == "--port" || arg == "--web-root") {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << arg << "\n";
        return ParseResult::Error;
      }
      const std::string value = argv[++i];
      if (arg == "--web-root") {
        options.web_root = value;
      } else {
        try {
          const int port = std::stoi(value);
          if (port < 1 || port > 65535) {
            std::cerr << "Port must be between 1 and 65535\n";
            return ParseResult::Error;
          }
          options.port = port;
        } catch (const std::exception&) {
          std::cerr << "Invalid port: " << value << "\n";
          return ParseResult::Error;
        }
      }
      continue;
    }
    std::cerr << "Unknown argument: " << arg << "\n";
    return ParseResult::Error;
  }
  return ParseResult::Ok;
}

}  // namespace

int main(int argc, char** argv) {
  Options options;
  const ParseResult parsed = parseArgs(argc, argv, options);
  if (parsed == ParseResult::Help) {
    printUsage(std::cout);
    return 0;
  }
  if (parsed == ParseResult::Error) {
    printUsage(std::cerr);
    return 2;
  }

  phy::web::HttpServer server(options.port, options.web_root);
  if (!server.start()) {
    std::cerr << "Failed to start HTTP server on port " << options.port << "\n";
    return 1;
  }

  installStopHandlers();
  std::cout << "PHYSim web dashboard: http://localhost:" << options.port << "/\n";
  std::cout << "Web root: " << options.web_root
            << " (press Ctrl+C to stop)\n";

  std::thread worker([&server]() { server.run(); });
  while (!g_stop_requested.load()) {
    std::this_thread::sleep_for(std::chrono::milliseconds(50));
  }
  server.stop();
  if (worker.joinable()) {
    worker.join();
  }
  std::cout << "Server stopped.\n";
  return 0;
}
