// Python bindings for wildfire_levelset via pybind11 + pyAMReX
//
// Build with: cmake -Dwildfire_levelset_PYTHON=ON ...
// Usage:
//   from pywildfire import wildfire
//   wildfire.load_inputs_file("inputs")
//   wildfire.step()

#include "../levelset_driver.H"

#include <stdexcept>
#include <string>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

namespace py = pybind11;

class WildfireSession {
public:
    void load_inputs_file(const std::string& path)
    {
        if (path.empty()) {
            throw std::runtime_error("load_inputs_file requires a non-empty path");
        }
        inputs_file_ = path;
    }

    void step()
    {
        if (inputs_file_.empty()) {
            throw std::runtime_error("No inputs file loaded. Call load_inputs_file(path) before step().");
        }
        if (phi_callback_.is_none()) {
            run_levelset_with_input_file(inputs_file_);
            return;
        }

        py::object cb = phi_callback_;
        int interval = phi_callback_interval_;
        auto callback = [cb](int step,
                             double time,
                             const std::vector<double>& phi,
                             int nx,
                             int ny,
                             double xlo,
                             double xhi,
                             double ylo,
                             double yhi)
        {
            py::gil_scoped_acquire gil;
            py::array_t<double> phi_np({ny, nx});
            auto out = phi_np.mutable_unchecked<2>();
            for (int j = 0; j < ny; ++j) {
                for (int i = 0; i < nx; ++i) {
                    out(j, i) = phi[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx)
                                  + static_cast<std::size_t>(i)];
                }
            }
            cb(step, time, phi_np, xlo, xhi, ylo, yhi);
        };

        run_levelset_with_input_file_callback(inputs_file_, interval, callback);
    }

    void register_phi_callback(py::object cb, int interval)
    {
        if (!PyCallable_Check(cb.ptr())) {
            throw std::runtime_error("register_phi_callback requires a callable object");
        }
        if (interval < 1) {
            throw std::runtime_error("callback interval must be >= 1");
        }
        phi_callback_ = std::move(cb);
        phi_callback_interval_ = interval;
    }

    void clear_phi_callback()
    {
        phi_callback_ = py::none();
        phi_callback_interval_ = 1;
    }

private:
    std::string inputs_file_;
    py::object phi_callback_ = py::none();
    int phi_callback_interval_ = 1;
};

PYBIND11_MODULE(pywildfire, m)
{
    m.doc() = "Python bindings for wildfire_levelset";

    py::class_<WildfireSession>(m, "WildfireSession")
        .def(py::init<>())
        .def("load_inputs_file", &WildfireSession::load_inputs_file,
             py::arg("path"),
             "Load an AMReX-style inputs file for the next run.")
           .def("register_phi_callback", &WildfireSession::register_phi_callback,
               py::arg("callback"), py::arg("interval") = 1,
               "Register callback(step, time, phi, xlo, xhi, ylo, yhi) during simulation.")
           .def("clear_phi_callback", &WildfireSession::clear_phi_callback,
               "Clear previously registered phi callback.")
        .def("step", &WildfireSession::step,
             "Run the wildfire simulation described by the loaded inputs file.");

    // Mirror pywarpx usage style: from pywildfire import wildfire
    m.attr("wildfire") = py::cast(WildfireSession{});
}
