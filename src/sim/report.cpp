// phy/sim/report.cpp
#include "phy/sim/report.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>

namespace phy::sim {

namespace {

std::string fmt(const char* f, double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), f, v);
  return buf;
}

std::string fmt_ber(double v) {
  if (v <= 0.0) return "0";
  char buf[32];
  std::snprintf(buf, sizeof(buf), "%.4e", v);
  return buf;
}

}  // namespace

bool write_csv(const std::string& path, const SweepResult& r) {
  std::ofstream f(path);
  if (!f) return false;
  f << "# sim_type=" << r.sim_type << ",name=" << r.name << ",qam=" << r.qam << ",mu=" << r.mu
    << ",n_fft=" << r.n_fft << ",n_rb=" << r.n_rb << ",n_sym=" << r.n_sym << "\n";
  f << "snr_db,ber_sim,ber_theory,errors,bits\n";
  for (const auto& p : r.points)
    f << fmt("%.2f", p.snr_db) << "," << fmt_ber(p.ber_sim) << "," << fmt_ber(p.ber_theory) << "," << p.errors << ","
      << p.bits << "\n";
  return static_cast<bool>(f);
}

std::string to_json(const SweepResult& r) {
  std::ostringstream o;
  o << "{\n";
  o << "  \"sim_type\": \"" << r.sim_type << "\",\n";
  o << "  \"name\": \"" << r.name << "\",\n";
  o << "  \"qam\": \"" << r.qam << "\",\n";
  o << "  \"mu\": " << r.mu << ",\n";
  o << "  \"n_fft\": " << r.n_fft << ",\n";
  o << "  \"n_rb\": " << r.n_rb << ",\n";
  o << "  \"n_sym\": " << r.n_sym << ",\n";
  o << "  \"elapsed_s\": " << fmt("%.3f", r.elapsed_s) << ",\n";
  o << "  \"throughput_mbps\": " << fmt("%.3f", r.throughput_mbps) << ",\n";
  o << "  \"metrics\": {";
  bool first_metric = true;
  for (const auto& [k, v] : r.metrics) {
    if (!first_metric) o << ", ";
    o << "\"" << k << "\": " << fmt("%.6f", v);
    first_metric = false;
  }
  o << "},\n";
  o << "  \"points\": [\n";
  for (std::size_t i = 0; i < r.points.size(); ++i) {
    const auto& p = r.points[i];
    o << "    {\"snr_db\": " << fmt("%.2f", p.snr_db) << ", \"ber_sim\": " << fmt_ber(p.ber_sim)
      << ", \"ber_theory\": " << fmt_ber(p.ber_theory) << ", \"errors\": " << p.errors << ", \"bits\": " << p.bits
      << "}";
    if (i + 1 < r.points.size()) o << ",";
    o << "\n";
  }
  o << "  ]\n}\n";
  return o.str();
}

std::string console_table(const SweepResult& r) {
  std::ostringstream o;
  char line[256];
  std::snprintf(line, sizeof(line), "%-8s %-12s %-12s %-10s %-16s\n", "SNR/dB", "BER(sim)", "BER(theory)", "errors", "bits");
  o << line;
  o << std::string(62, '-') << "\n";
  for (const auto& p : r.points) {
    std::snprintf(line, sizeof(line), "%-8.2f %-12.3e %-12.3e %-10llu %-16llu\n", p.snr_db, p.ber_sim, p.ber_theory,
                  static_cast<unsigned long long>(p.errors), static_cast<unsigned long long>(p.bits));
    o << line;
  }
  return o.str();
}

namespace {

// Log-y line chart (SVG). Grid lines are automatically placed at powers of ten.
std::string make_svg(const SweepResult& r, int w, int h) {
  const int ml = 78, mr = 18, mt = 34, mb = 56;
  const int pw = w - ml - mr;
  const int ph = h - mt - mb;

  // x-axis range
  double xlo = 1e9, xhi = -1e9;
  for (const auto& p : r.points) {
    xlo = std::min(xlo, static_cast<double>(p.snr_db));
    xhi = std::max(xhi, static_cast<double>(p.snr_db));
  }
  if (r.points.empty()) {
    xlo = 0;
    xhi = 20;
  }
  if (xhi - xlo < 1e-6) {
    xlo -= 1.0;
    xhi += 1.0;
  }

  // y-axis range (log10)
  double ylo = 0.0, yhi = -6.0;
  bool any = false;
  for (const auto& p : r.points) {
    const double cands[2] = {p.ber_sim, p.ber_theory};
    for (double c : cands) {
      if (c > 0.0) {
        const double l = std::log10(c);
        ylo = any ? std::min(ylo, l) : l;
        yhi = any ? std::max(yhi, l) : l;
        any = true;
      }
    }
  }
  if (!any) {
    ylo = -6;
    yhi = 0;
  }
  ylo = std::floor(ylo) - 0.35;
  yhi = std::ceil(yhi) + 0.25;
  if (yhi - ylo < 1.0) yhi = ylo + 1.0;

  auto xmap = [&](double x) { return ml + (x - xlo) / (xhi - xlo) * pw; };
  auto ymap = [&](double v) {
    const double l = std::log10(std::max(v, 1e-30));
    return mt + (yhi - l) / (yhi - ylo) * ph;
  };

  std::ostringstream s;
  s << "<svg width=\"" << w << "\" height=\"" << h << "\" viewBox=\"0 0 " << w << " " << h
    << "\" xmlns=\"http://www.w3.org/2000/svg\" font-family=\"Segoe UI, Arial, sans-serif\">\n";
  s << "<rect width=\"100%\" height=\"100%\" fill=\"#0f1720\"/>\n";

  // vertical grid + x ticks
  for (int i = 0; i <= 10; ++i) {
    const double xv = xlo + (xhi - xlo) * i / 10.0;
    const double px = xmap(xv);
    s << "<line x1=\"" << px << "\" y1=\"" << mt << "\" x2=\"" << px << "\" y2=\"" << (mt + ph)
      << "\" stroke=\"#1f2b38\" stroke-width=\"1\"/>\n";
    if (i % 2 == 0) {
      s << "<text x=\"" << px << "\" y=\"" << (mt + ph + 20) << "\" fill=\"#8fa3b8\" font-size=\"12\" text-anchor=\"middle\">"
        << fmt("%.0f", xv) << "</text>\n";
    }
  }
  // horizontal grid + y ticks
  for (int d = static_cast<int>(std::floor(ylo)); d <= static_cast<int>(std::ceil(yhi)); ++d) {
    const double py = mt + (yhi - d) / (yhi - ylo) * ph;
    s << "<line x1=\"" << ml << "\" y1=\"" << py << "\" x2=\"" << (ml + pw) << "\" y2=\"" << py
      << "\" stroke=\"#1f2b38\" stroke-width=\"1\"/>\n";
    s << "<text x=\"" << (ml - 10) << "\" y=\"" << (py + 4)
      << "\" fill=\"#8fa3b8\" font-size=\"12\" text-anchor=\"end\">1e" << d << "</text>\n";
  }

  // theory curve (dashed)
  {
    std::ostringstream path;
    bool started = false;
    for (const auto& p : r.points) {
      if (p.ber_theory <= 0.0) continue;
      path << (started ? " L " : "M ") << xmap(p.snr_db) << " " << ymap(p.ber_theory);
      started = true;
    }
    if (started)
      s << "<path d=\"" << path.str()
        << "\" fill=\"none\" stroke=\"#f2b134\" stroke-width=\"1.6\" stroke-dasharray=\"6 4\"/>\n";
  }
  // simulation curve
  {
    std::ostringstream path;
    bool started = false;
    for (const auto& p : r.points) {
      if (p.ber_sim <= 0.0) continue;
      path << (started ? " L " : "M ") << xmap(p.snr_db) << " " << ymap(p.ber_sim);
      started = true;
    }
    if (started) s << "<path d=\"" << path.str() << "\" fill=\"none\" stroke=\"#39d0ff\" stroke-width=\"2\"/>\n";
    for (const auto& p : r.points) {
      if (p.ber_sim <= 0.0) continue;
      s << "<circle cx=\"" << xmap(p.snr_db) << "\" cy=\"" << ymap(p.ber_sim)
        << "\" r=\"3.2\" fill=\"#39d0ff\"/>\n";
    }
  }

  // axis labels
  s << "<text x=\"" << (ml + pw / 2) << "\" y=\"" << (h - 12)
    << "\" fill=\"#c9d6e3\" font-size=\"13\" text-anchor=\"middle\">SNR per RE (dB)</text>\n";
  s << "<text x=\"16\" y=\"" << (mt + ph / 2)
    << "\" fill=\"#c9d6e3\" font-size=\"13\" text-anchor=\"middle\" transform=\"rotate(-90 16 " << (mt + ph / 2)
    << ")\">BER</text>\n";
  s << "<text x=\"" << ml << "\" y=\"20\" fill=\"#e6eef7\" font-size=\"14\">" << r.name << "  (" << r.qam << ", mu=" << r.mu
    << ", n_fft=" << r.n_fft << ", n_rb=" << r.n_rb << ")</text>\n";
  // legend
  s << "<rect x=\"" << (ml + pw - 190) << "\" y=\"" << (mt + 8) << "\" width=\"182\" height=\"42\" fill=\"#16212c\" stroke=\"#263443\"/>\n";
  s << "<line x1=\"" << (ml + pw - 180) << "\" y1=\"" << (mt + 22) << "\" x2=\"" << (ml + pw - 155) << "\" y2=\""
    << (mt + 22) << "\" stroke=\"#39d0ff\" stroke-width=\"2\"/>\n";
  s << "<text x=\"" << (ml + pw - 148) << "\" y=\"" << (mt + 26) << "\" fill=\"#c9d6e3\" font-size=\"12\">simulated</text>\n";
  s << "<line x1=\"" << (ml + pw - 180) << "\" y1=\"" << (mt + 38) << "\" x2=\"" << (ml + pw - 155) << "\" y2=\""
    << (mt + 38) << "\" stroke=\"#f2b134\" stroke-width=\"1.6\" stroke-dasharray=\"6 4\"/>\n";
  s << "<text x=\"" << (ml + pw - 148) << "\" y=\"" << (mt + 42) << "\" fill=\"#c9d6e3\" font-size=\"12\">theory</text>\n";
  s << "</svg>\n";
  return s.str();
}

}  // namespace

bool write_html(const std::string& path, const SweepResult& r) {
  std::ofstream f(path);
  if (!f) return false;
  f << "<!doctype html>\n<html lang=\"zh-CN\"><head><meta charset=\"utf-8\">\n"
    << "<title>" << r.name << " - PHYSim report</title>\n"
    << "<style>body{background:#0b1117;color:#dbe6f1;font-family:Segoe UI,Arial,sans-serif;margin:0;padding:24px}"
       "h1{font-size:20px;margin:0 0 4px}h2{font-size:15px;margin:28px 0 8px;color:#9fb4c9}"
       "table{border-collapse:collapse;font-size:13px;min-width:520px}"
       "th,td{border:1px solid #263443;padding:6px 12px;text-align:right}"
       "th{background:#16212c;color:#9fb4c9;font-weight:600}"
       ".meta{color:#8fa3b8;font-size:13px;margin-bottom:18px}"
       "code{background:#16212c;padding:1px 6px;border-radius:4px}</style></head><body>\n";
  f << "<h1>" << r.name << "</h1>\n<div class=\"meta\">sim_type=<code>" << r.sim_type << "</code> qam=<code>" << r.qam
    << "</code> mu=<code>" << r.mu << "</code> n_fft=<code>" << r.n_fft << "</code> n_rb=<code>" << r.n_rb
    << "</code> n_sym=<code>" << r.n_sym << "</code> elapsed=<code>" << fmt("%.2f", r.elapsed_s) << " s</code> throughput=<code>"
    << fmt("%.1f", r.throughput_mbps) << " Mbps</code></div>\n";
  f << make_svg(r, 820, 470);
  f << "<h2>Data table</h2>\n<table><tr><th>SNR/dB</th><th>BER(sim)</th><th>BER(theory)</th><th>errors</th><th>bits</th></tr>\n";
  for (const auto& p : r.points) {
    f << "<tr><td>" << fmt("%.2f", p.snr_db) << "</td><td>" << fmt_ber(p.ber_sim) << "</td><td>" << fmt_ber(p.ber_theory)
      << "</td><td>" << p.errors << "</td><td>" << p.bits << "</td></tr>\n";
  }
  f << "</table>\n</body></html>\n";
  return static_cast<bool>(f);
}

}  // namespace phy::sim
