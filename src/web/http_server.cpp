// src/web/http_server.cpp
// Zero-dependency HTTP server: WinSock on Windows, BSD sockets elsewhere.
#include "phy/web/http_server.h"

#include <algorithm>
#include <chrono>
#include <cctype>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <winsock2.h>
#include <ws2tcpip.h>
#if defined(_MSC_VER)
#pragma comment(lib, "ws2_32.lib")
#endif
#else
#include <arpa/inet.h>
#include <fcntl.h>
#include <netinet/in.h>
#include <sys/select.h>
#include <sys/socket.h>
#include <unistd.h>
#endif

namespace phy::web {
namespace {

#ifdef _WIN32
using SocketHandle = SOCKET;
constexpr SocketHandle kInvalidSocket = INVALID_SOCKET;
inline void closeSocket(SocketHandle s) { ::closesocket(s); }
#else
using SocketHandle = int;
constexpr SocketHandle kInvalidSocket = -1;
inline void closeSocket(SocketHandle s) { ::close(s); }
#endif

struct ResultEntry {
  std::string name;
  std::int64_t epoch = 0;
  std::uintmax_t size = 0;
};

std::filesystem::path resultsRoot(const std::string& web_root) {
  // Default layout: <repo>/web and <repo>/results are siblings.
  return std::filesystem::absolute(std::filesystem::path(web_root))
      .lexically_normal()
      .parent_path() / "results";
}

bool sendAll(SocketHandle client, const std::string& data) {
  std::size_t offset = 0;
  while (offset < data.size()) {
    const std::size_t chunk = std::min<std::size_t>(data.size() - offset, 1u << 20);
    const int sent = ::send(client, data.data() + offset, static_cast<int>(chunk), 0);
    if (sent <= 0) {
      return false;
    }
    offset += static_cast<std::size_t>(sent);
  }
  return true;
}

}  // namespace

HttpServer::HttpServer(int port, std::string web_root)
    : port_(port), web_root_(std::move(web_root)) {}

HttpServer::~HttpServer() { stop(); }

bool HttpServer::start() {
  if (running_.load()) {
    return true;
  }

  const std::intptr_t previous = listen_socket_.load();
  if (previous >= 0) {
    closeSocket(static_cast<SocketHandle>(previous));
    listen_socket_.store(-1);
  }

#ifdef _WIN32
  if (!ws_initialized_.load()) {
    WSADATA data{};
    if (::WSAStartup(MAKEWORD(2, 2), &data) != 0) {
      return false;
    }
    ws_initialized_.store(true);
  }
#endif

  const SocketHandle fd = ::socket(AF_INET, SOCK_STREAM, IPPROTO_TCP);
  if (fd == kInvalidSocket) {
#ifdef _WIN32
    if (ws_initialized_.exchange(false)) {
      ::WSACleanup();
    }
#endif
    return false;
  }

  int reuse = 1;
  ::setsockopt(fd, SOL_SOCKET, SO_REUSEADDR,
               reinterpret_cast<const char*>(&reuse), sizeof(reuse));

  sockaddr_in addr{};
  addr.sin_family = AF_INET;
  addr.sin_addr.s_addr = htonl(INADDR_ANY);
  addr.sin_port = htons(static_cast<std::uint16_t>(port_));

  bool ok = ::bind(fd, reinterpret_cast<const sockaddr*>(&addr), sizeof(addr)) == 0;
  if (ok) {
    ok = ::listen(fd, 16) == 0;
  }
  if (ok) {
#ifdef _WIN32
    u_long nonblocking = 1;
    ok = ::ioctlsocket(fd, FIONBIO, &nonblocking) == 0;
#else
    const int flags = ::fcntl(fd, F_GETFL, 0);
    ok = flags >= 0 && ::fcntl(fd, F_SETFL, flags | O_NONBLOCK) == 0;
#endif
  }
  if (!ok) {
    closeSocket(fd);
#ifdef _WIN32
    if (ws_initialized_.exchange(false)) {
      ::WSACleanup();
    }
#endif
    return false;
  }

  listen_socket_.store(static_cast<std::intptr_t>(fd));
  running_.store(true);
  return true;
}

void HttpServer::stop() {
  bool expected = true;
  if (!running_.compare_exchange_strong(expected, false)) {
    return;
  }
  const std::intptr_t raw = listen_socket_.exchange(-1);
  if (raw >= 0) {
    closeSocket(static_cast<SocketHandle>(raw));
  }
#ifdef _WIN32
  if (ws_initialized_.exchange(false)) {
    ::WSACleanup();
  }
#endif
}

void HttpServer::run() {
  if (!running_.load()) {
    return;
  }
  const SocketHandle listener = static_cast<SocketHandle>(listen_socket_.load());

  while (running_.load()) {
    fd_set read_set;
    FD_ZERO(&read_set);
    FD_SET(listener, &read_set);
    timeval timeout{};
    timeout.tv_sec = 0;
    timeout.tv_usec = 200000;  // 200 ms, so stop() is observed quickly.
#ifdef _WIN32
    const int ready = ::select(0, &read_set, nullptr, nullptr, &timeout);
#else
    const int ready = ::select(static_cast<int>(listener) + 1, &read_set,
                               nullptr, nullptr, &timeout);
#endif
    if (ready <= 0 || !FD_ISSET(listener, &read_set)) {
      continue;
    }

    sockaddr_in peer{};
#ifdef _WIN32
    int peer_len = sizeof(peer);
#else
    socklen_t peer_len = sizeof(peer);
#endif
    const SocketHandle client =
        ::accept(listener, reinterpret_cast<sockaddr*>(&peer), &peer_len);
    if (client == kInvalidSocket) {
      continue;
    }
    handleClient(client);
    closeSocket(client);
  }
}

bool HttpServer::readRequest(std::intptr_t client, std::string& out) {
  out.clear();
  const SocketHandle fd = static_cast<SocketHandle>(client);
  const std::string delimiter = "\r\n\r\n";

  while (out.find(delimiter) == std::string::npos && out.size() < 65536) {
    fd_set read_set;
    FD_ZERO(&read_set);
    FD_SET(fd, &read_set);
    timeval timeout{};
    timeout.tv_sec = 5;
#ifdef _WIN32
    if (::select(0, &read_set, nullptr, nullptr, &timeout) <= 0) {
      return false;
    }
#else
    if (::select(static_cast<int>(fd) + 1, &read_set, nullptr, nullptr,
                 &timeout) <= 0) {
      return false;
    }
#endif
    char buffer[4096];
    const int received = ::recv(fd, buffer, sizeof(buffer), 0);
    if (received <= 0) {
      return false;
    }
    out.append(buffer, static_cast<std::size_t>(received));
  }
  return out.find(delimiter) != std::string::npos;
}

void HttpServer::handleClient(std::intptr_t client) const {
  std::string raw;
  if (!readRequest(client, raw)) {
    return;
  }

  Request req;
  {
    std::istringstream stream(raw);
    std::string line;
    std::getline(stream, line);
    if (!line.empty() && line.back() == '\r') {
      line.pop_back();
    }
    std::istringstream request_line(line);
    std::string version;
    request_line >> req.method >> req.path >> version;
  }
  if (req.method.empty() || req.path.empty()) {
    return;
  }

  const std::size_t question = req.path.find('?');
  if (question != std::string::npos) {
    req.query = req.path.substr(question + 1);
    req.path.erase(question);
  }

  const Response response = handleRequest(req);
  std::ostringstream out;
  out << "HTTP/1.1 " << response.status << " " << statusText(response.status)
      << "\r\n"
      << "Content-Type: " << response.content_type << "\r\n"
      << "Content-Length: " << response.body.size() << "\r\n"
      << "Connection: close\r\n"
      << "Cache-Control: no-store\r\n"
      << "\r\n"
      << response.body;
  sendAll(static_cast<SocketHandle>(client), out.str());
}

HttpServer::Response HttpServer::handleRequest(const Request& req) const {
  if (req.method != "GET") {
    return {405, "application/json; charset=utf-8",
            "{\"error\":\"method not allowed\"}"};
  }
  if (req.path == "/" || req.path == "/index.html") {
    return serveStaticFile("index.html");
  }
  if (req.path == "/app.js" || req.path == "/style.css") {
    return serveStaticFile(req.path.substr(1));
  }
  if (req.path == "/api/results") {
    return apiResults();
  }
  if (req.path == "/api/result") {
    return apiResult(req.query);
  }
  return {404, "application/json; charset=utf-8", "{\"error\":\"not found\"}"};
}

HttpServer::Response HttpServer::serveStaticFile(const std::string& file_name) const {
  // Only a fixed allow-list of static assets can ever be served.
  if (file_name != "index.html" && file_name != "app.js" && file_name != "style.css") {
    return {404, "application/json; charset=utf-8", "{\"error\":\"not found\"}"};
  }
  const std::filesystem::path root =
      std::filesystem::absolute(std::filesystem::path(web_root_)).lexically_normal();
  const std::filesystem::path path = root / file_name;
  std::error_code ec;
  if (!std::filesystem::is_regular_file(path, ec)) {
    return {404, "application/json; charset=utf-8", "{\"error\":\"not found\"}"};
  }
  return {200, mimeType(file_name), readFile(path.string())};
}

HttpServer::Response HttpServer::apiResults() const {
  const std::filesystem::path root = resultsRoot(web_root_);
  std::error_code ec;
  std::filesystem::directory_iterator it(root, ec);
  if (ec) {
    return {200, "application/json; charset=utf-8", "[]"};
  }

  std::vector<ResultEntry> entries;
  for (const auto& item : it) {
    if (ec) {
      break;
    }
    if (!std::filesystem::is_regular_file(item.status(ec)) || ec) {
      continue;
    }
    if (item.path().extension() != ".json") {
      continue;
    }
    ResultEntry entry;
    entry.name = item.path().filename().string();
    entry.size = item.file_size(ec);
    if (ec) {
      continue;
    }
    entry.epoch = fileMtimeEpoch(item.last_write_time(ec));
    if (ec) {
      entry.epoch = 0;
    }
    entries.push_back(std::move(entry));
  }

  std::sort(entries.begin(), entries.end(), [](const ResultEntry& a, const ResultEntry& b) {
    if (a.epoch != b.epoch) {
      return a.epoch > b.epoch;
    }
    return a.name < b.name;
  });

  std::ostringstream out;
  out << '[';
  for (std::size_t i = 0; i < entries.size(); ++i) {
    if (i != 0) {
      out << ',';
    }
    out << "{\"name\":\"" << jsonEscape(entries[i].name)
        << "\",\"mtime\":\"" << fileMtimeString(entries[i].epoch)
        << "\",\"mtime_epoch\":" << entries[i].epoch
        << ",\"size\":" << entries[i].size << '}';
  }
  out << ']';
  return {200, "application/json; charset=utf-8", out.str()};
}

HttpServer::Response HttpServer::apiResult(const std::string& query) const {
  const std::string name = queryValue(query, "name");
  const std::string extension = ".json";
  bool valid = !name.empty() && name.size() <= 255 && name.size() > extension.size() &&
               name.compare(name.size() - extension.size(), extension.size(), extension) == 0 &&
               name.find('/') == std::string::npos &&
               name.find('\\') == std::string::npos &&
               name.find("..") == std::string::npos;
  for (unsigned char c : name) {
    if (c < 0x20 || c == 0x7f) {
      valid = false;
    }
  }
  if (!valid) {
    return {400, "application/json; charset=utf-8", "{\"error\":\"invalid name\"}"};
  }

  const std::filesystem::path root = resultsRoot(web_root_);
  std::error_code ec;
  const std::filesystem::path canonical_root = std::filesystem::weakly_canonical(root, ec);
  if (ec) {
    return {404, "application/json; charset=utf-8", "{\"error\":\"not found\"}"};
  }
  const std::filesystem::path file = std::filesystem::weakly_canonical(root / name, ec);
  if (ec || file.parent_path() != canonical_root ||
      !std::filesystem::is_regular_file(file, ec)) {
    return {404, "application/json; charset=utf-8", "{\"error\":\"not found\"}"};
  }
  return {200, "application/json; charset=utf-8", readFile(file.string())};
}

std::string HttpServer::statusText(int status) {
  switch (status) {
    case 200:
      return "OK";
    case 400:
      return "Bad Request";
    case 404:
      return "Not Found";
    case 405:
      return "Method Not Allowed";
    case 500:
      return "Internal Server Error";
    default:
      return "OK";
  }
}

std::string HttpServer::mimeType(const std::string& file_name) {
  const std::size_t dot = file_name.rfind('.');
  std::string ext = dot == std::string::npos ? std::string() : file_name.substr(dot);
  std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c) {
    return static_cast<char>(std::tolower(c));
  });
  if (ext == ".html" || ext == ".htm") {
    return "text/html; charset=utf-8";
  }
  if (ext == ".js") {
    return "text/javascript; charset=utf-8";
  }
  if (ext == ".css") {
    return "text/css; charset=utf-8";
  }
  if (ext == ".json") {
    return "application/json; charset=utf-8";
  }
  if (ext == ".svg") {
    return "image/svg+xml";
  }
  return "application/octet-stream";
}

std::string HttpServer::urlDecode(const std::string& s) {
  std::string out;
  out.reserve(s.size());
  for (std::size_t i = 0; i < s.size(); ++i) {
    if (s[i] == '+') {
      out.push_back(' ');
    } else if (s[i] == '%' && i + 2 < s.size() &&
               std::isxdigit(static_cast<unsigned char>(s[i + 1])) &&
               std::isxdigit(static_cast<unsigned char>(s[i + 2]))) {
      const auto hex = [](char c) {
        const unsigned char value = static_cast<unsigned char>(c);
        return static_cast<unsigned char>(
            value >= '0' && value <= '9'
                ? value - '0'
                : (std::tolower(value) - 'a' + 10));
      };
      out.push_back(static_cast<char>(hex(s[i + 1]) * 16 + hex(s[i + 2])));
      i += 2;
    } else {
      out.push_back(s[i]);
    }
  }
  return out;
}

std::string HttpServer::queryValue(const std::string& query, const std::string& key) {
  std::size_t start = 0;
  while (start < query.size()) {
    const std::size_t end = query.find('&', start);
    const std::string part = query.substr(start, end == std::string::npos
                                                     ? std::string::npos
                                                     : end - start);
    const std::size_t equal = part.find('=');
    if (equal != std::string::npos && part.substr(0, equal) == key) {
      return urlDecode(part.substr(equal + 1));
    }
    if (end == std::string::npos) {
      break;
    }
    start = end + 1;
  }
  return {};
}

std::string HttpServer::jsonEscape(const std::string& s) {
  std::ostringstream out;
  for (unsigned char c : s) {
    switch (c) {
      case '"':
        out << "\\\"";
        break;
      case '\\':
        out << "\\\\";
        break;
      case '\b':
        out << "\\b";
        break;
      case '\f':
        out << "\\f";
        break;
      case '\n':
        out << "\\n";
        break;
      case '\r':
        out << "\\r";
        break;
      case '\t':
        out << "\\t";
        break;
      default:
        if (c < 0x20) {
          out << "\\u00" << std::hex << std::setw(2) << std::setfill('0')
              << static_cast<int>(c) << std::dec;
        } else {
          out << static_cast<char>(c);
        }
        break;
    }
  }
  return out.str();
}

std::string HttpServer::readFile(const std::string& path) {
  std::ifstream input(path, std::ios::binary);
  if (!input) {
    return {};
  }
  std::ostringstream out;
  out << input.rdbuf();
  return out.str();
}

std::int64_t HttpServer::fileMtimeEpoch(const std::filesystem::file_time_type& ft) {
  // file_time_type::clock is not guaranteed to share system_clock's epoch (and older
  // libstdc++ has no Clock::to_sys). Anchor both clocks "now" and convert the delta.
  using Clock = std::filesystem::file_time_type::clock;
  const auto file_now = Clock::now();
  const auto system_now = std::chrono::system_clock::now();
  const auto delta = std::chrono::duration_cast<std::chrono::system_clock::duration>(ft - file_now);
  const auto system_time = system_now + delta;
  return static_cast<std::int64_t>(
      std::chrono::duration_cast<std::chrono::seconds>(system_time.time_since_epoch()).count());
}

std::string HttpServer::fileMtimeString(std::int64_t epoch_seconds) {
  const std::time_t raw = static_cast<std::time_t>(epoch_seconds);
  const std::tm* stamp = std::gmtime(&raw);
  if (stamp == nullptr) {
    return {};
  }
  const std::tm copy = *stamp;
  std::ostringstream out;
  out << std::put_time(&copy, "%Y-%m-%d %H:%M:%S");
  return out.str();
}

}  // namespace phy::web
