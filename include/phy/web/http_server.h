// phy/web/http_server.h
// Minimal zero-dependency HTTP server for the PHYSim web dashboard.
// Platform socket details are intentionally hidden in http_server.cpp.
#pragma once

#include <atomic>
#include <cstdint>
#include <filesystem>
#include <string>

namespace phy::web {

class HttpServer {
 public:
  HttpServer(int port, std::string web_root);
  ~HttpServer();

  HttpServer(const HttpServer&) = delete;
  HttpServer& operator=(const HttpServer&) = delete;

  // Create/bind the listening socket. Returns false on failure.
  bool start();

  // Blocking service loop; call from a worker thread if stop() is needed.
  void run();

  // Ask run() to return. Safe to call from another thread.
  void stop();

 private:
  struct Request {
    std::string method;
    std::string path;
    std::string query;
  };

  struct Response {
    int status = 200;
    std::string content_type;
    std::string body;
  };

  void handleClient(std::intptr_t client) const;
  Response handleRequest(const Request& req) const;
  Response serveStaticFile(const std::string& file_name) const;
  Response apiResults() const;
  Response apiResult(const std::string& query) const;

  static bool readRequest(std::intptr_t client, std::string& out);
  static std::string statusText(int status);
  static std::string mimeType(const std::string& file_name);
  static std::string urlDecode(const std::string& s);
  static std::string queryValue(const std::string& query, const std::string& key);
  static std::string jsonEscape(const std::string& s);
  static std::string readFile(const std::string& path);
  static std::string fileMtimeString(std::int64_t epoch_seconds);
  static std::int64_t fileMtimeEpoch(const std::filesystem::file_time_type& ft);

  int port_ = 8080;
  std::string web_root_{"web"};
  std::atomic<bool> running_{false};
  std::atomic<bool> ws_initialized_{false};
  // SOCKET on Windows, fd on POSIX, stored as an integer to keep this header
  // free of platform headers.
  std::atomic<std::intptr_t> listen_socket_{-1};
};

}  // namespace phy::web
