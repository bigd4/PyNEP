#include "nep.h"
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <utility>
#include <time.h>

#include <pybind11/iostream.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
namespace py = pybind11;

// The native cache is reused by later calls. Give each caller a separate
// NumPy buffer without converting individual values to Python floats.
static py::array_t<double> copy_array(const std::vector<double>& values)
{
  py::array_t<double> result(static_cast<py::ssize_t>(values.size()));
  if (!values.empty())
    std::memcpy(result.mutable_data(), values.data(), values.size() * sizeof(double));
  return result;
}

struct Atom {
  int N = 0;
  std::vector<int> type;
  std::vector<double> box, position, potential, force, virial, descriptor, latent, B_projection;
};

class NepCalculator
{
public:
  NepCalculator(std::string);
  void setAtoms(int, std::vector<int>, std::vector<double>, std::vector<double>);
  void calculate();
  bool has_efs() const { return HAS_CALCULATED; }
  py::tuple efs_arrays(bool with_virials);
  py::array_t<double> latent_array();
  py::tuple descriptor_grad_arrays(py::array_t<double, py::array::c_style> weights);
  py::dict info;
  std::vector<double> getPotentialEnergy();
  std::vector<double> getForces();
  std::vector<double> getVirials();
  std::vector<double> getDescriptors();
  std::vector<double> getLatent();
  std::vector<double> getB_projection();
  size_t geometry_width(bool projection) const;
  void projection_into(py::array_t<double, py::array::c_style> out);
  py::array_t<double> getDescriptors_array() { return geometry_array(false); }
  py::array_t<double> getB_projection_array() { return geometry_array(true); }
  py::array_t<double> getProjectionFromDescriptors_array(
    py::array_t<double, py::array::c_style> q) const;
  std::tuple<std::vector<double>, std::vector<double>> getDescriptorsGrad(const std::vector<double>& df_dq);

private:
  void calculate_latent();
  py::array_t<double> geometry_array(bool projection);
  Atom atom;
  NEP3 calc;
  std::string model_file;
  bool HAS_CALCULATED = false;
};

NepCalculator::NepCalculator(std::string _model_file)
{
  model_file = _model_file;
  py::scoped_ostream_redirect stream(
    std::cout,                                // std::ostream&
    py::module_::import("sys").attr("stdout") // Python output
  );
  calc = NEP3(model_file);
  info["version"] = calc.paramb.version;
  info["zbl"] = calc.zbl.enabled;
  info["radial_cutoff"] = calc.paramb.rc_radial;
  info["angular_cutoff"] = calc.paramb.rc_angular;
  info["n_max_radial"] = calc.paramb.n_max_radial;
  info["n_max_angular"] = calc.paramb.n_max_angular;
  info["basis_size_radial"] = calc.paramb.basis_size_radial;
  info["basis_size_angular"] = calc.paramb.basis_size_angular;
  info["l_max_3body"] = calc.paramb.L_max;
  info["num_node"] = calc.annmb.dim;
  info["num_para"] = calc.annmb.num_para;
  info["element_list"] = calc.element_list;
}

void NepCalculator::setAtoms(
  int _N, std::vector<int> _type, std::vector<double> _box, std::vector<double> _position)
{
  if (_N <= 0 || _type.size() != size_t(_N) || _box.size() != 9 ||
      _position.size() != size_t(_N) * 3)
    throw py::value_error("Invalid structure dimensions");
  for (int t : _type)
    if (t < 0 || t >= calc.paramb.num_types)
      throw py::value_error("Invalid model type");
  // Each instance owns one model. ASE may request stress after energy or
  // forces, and a successful compute already produced the virials.
  if (HAS_CALCULATED && atom.box == _box && atom.position == _position && atom.type == _type)
    return;
  atom.N = _N;
  atom.box = std::move(_box);
  atom.type = std::move(_type);
  atom.position = std::move(_position);
  HAS_CALCULATED = false;
}

void NepCalculator::calculate()
{
  if (!HAS_CALCULATED) {
    atom.potential.resize(atom.N);
    atom.force.resize(3 * size_t(atom.N));
    atom.virial.resize(9 * size_t(atom.N));
    calc.compute(atom.type, atom.box, atom.position, atom.potential, atom.force, atom.virial);
    HAS_CALCULATED = true;
  }
}

py::tuple NepCalculator::efs_arrays(bool with_virials)
{
  calculate();
  py::object virials = py::none();
  if (with_virials)
    virials = copy_array(atom.virial);
  return py::make_tuple(copy_array(atom.potential), copy_array(atom.force), virials);
}

py::tuple NepCalculator::descriptor_grad_arrays(py::array_t<double, py::array::c_style> weights)
{
  if (weights.ndim() != 1 || weights.size() != py::ssize_t(atom.N) * calc.annmb.dim)
    throw py::value_error("Wrong number of descriptor derivatives");
  // A contiguous NumPy view need not be aligned. Copy its bytes into the
  // vector required by compute_grad without dereferencing an unaligned double.
  std::vector<double> input(weights.size());
  if (!input.empty())
    std::memcpy(input.data(), weights.data(), input.size() * sizeof(double));
  auto gradients = getDescriptorsGrad(input);
  return py::make_tuple(copy_array(std::get<0>(gradients)), copy_array(std::get<1>(gradients)));
}

std::vector<double> NepCalculator::getPotentialEnergy()
{
  calculate();
  return atom.potential;
}

std::vector<double> NepCalculator::getForces()
{
  calculate();
  return atom.force;
}

std::vector<double> NepCalculator::getVirials()
{
  calculate();
  return atom.virial;
}

std::vector<double> NepCalculator::getDescriptors()
{
  atom.descriptor.resize(size_t(atom.N) * calc.annmb.dim);
  calc.find_descriptor(atom.type, atom.box, atom.position, atom.descriptor);
  return atom.descriptor;
}

std::tuple<std::vector<double>, std::vector<double>> NepCalculator::getDescriptorsGrad(const std::vector<double>& df_dq)
{
  std::vector<double> force(3 * size_t(atom.N)), virial(9 * size_t(atom.N));
  calc.compute_grad(atom.type, atom.box, atom.position, df_dq, force, virial);
  return std::make_tuple(std::move(force), std::move(virial));
}

void NepCalculator::calculate_latent()
{
  atom.latent.resize(size_t(atom.N) * calc.annmb.num_neurons1);
  calc.find_latent_space(atom.type, atom.box, atom.position, atom.latent);
}

py::array_t<double> NepCalculator::latent_array()
{
  calculate_latent();
  return copy_array(atom.latent);
}

std::vector<double> NepCalculator::getLatent()
{
  calculate_latent();
  return atom.latent;
}

std::vector<double> NepCalculator::getB_projection()
{
  atom.B_projection.resize(size_t(atom.N) * calc.annmb.num_neurons1 * (calc.annmb.dim + 2));
  calc.find_B_projection(atom.type, atom.box, atom.position, atom.B_projection);
  return atom.B_projection;
}

size_t NepCalculator::geometry_width(bool projection) const
{
  const size_t n = atom.type.size();
  if (!n || n != static_cast<size_t>(atom.N) || atom.box.size() != 9 ||
      atom.position.size() != 3 * n) {
    throw py::value_error("Call setAtoms with a nonempty, valid structure first");
  }
  for (int type : atom.type) {
    if (type < 0 || type >= calc.paramb.num_types)
      throw py::value_error("Atom type is not present in the model");
  }
  if (projection && calc.paramb.model_type != 0)
    throw py::value_error("B projection requires a potential model");
  const size_t width = projection
    ? static_cast<size_t>(calc.annmb.num_neurons1) * (calc.annmb.dim + 2)
    : static_cast<size_t>(calc.annmb.dim);
  if (!width || n > static_cast<size_t>(std::numeric_limits<int>::max()) / width)
    throw py::value_error("Output exceeds the CPU implementation's index range");
  return width;
}

void NepCalculator::projection_into(py::array_t<double, py::array::c_style> out)
{
  const auto width = static_cast<py::ssize_t>(geometry_width(true));
  if (out.ndim() != 2 || out.shape(0) != atom.N || out.shape(1) != width)
    throw py::value_error("Expected one B projection row per atom with the model's width");
  if (reinterpret_cast<std::uintptr_t>(out.data()) % alignof(double))
    throw py::value_error("B projection output must be aligned for double precision");
  calc.find_B_projection_into(atom.type, atom.box, atom.position, out.mutable_data(), out.size());
}

py::array_t<double> NepCalculator::geometry_array(bool projection)
{
  const size_t width = geometry_width(projection);
  const size_t n = atom.type.size();

  // NEP3 writes to a vector. Transfer its ownership so the array needs no
  // copy and stays valid across setAtoms, later calls, and calculator deletion.
  std::unique_ptr<std::vector<double>> storage(new std::vector<double>());
  {
    storage->resize(n * width);
    if (projection)
      calc.find_B_projection(atom.type, atom.box, atom.position, *storage);
    else
      calc.find_descriptor(atom.type, atom.box, atom.position, *storage);
  }
  auto* values = storage.get();
  py::capsule owner(values, [](void* ptr) { delete static_cast<std::vector<double>*>(ptr); });
  storage.release();
  return py::array_t<double>(static_cast<py::ssize_t>(values->size()), values->data(), owner);
}

py::array_t<double> NepCalculator::getProjectionFromDescriptors_array(
  py::array_t<double, py::array::c_style> q) const
{
  const auto& ann = calc.annmb;
  const int dim = ann.dim;
  const int neurons = ann.num_neurons1;
  const int width = neurons * (dim + 2);
  if (calc.paramb.model_type != 0 || (calc.paramb.version != 3 && calc.paramb.num_types != 1)) {
    throw py::value_error("Expected a shared ANN or single-element potential");
  }
  if (q.ndim() != 2 || q.shape(1) != dim)
    throw py::value_error("Expected scaled descriptors with shape (N, model descriptor dimension)");
  if (reinterpret_cast<std::uintptr_t>(q.data()) % alignof(double) != 0)
    throw py::value_error("Scaled descriptors must be aligned for double precision");
  const py::ssize_t count = q.shape(0);
  py::array_t<double> result({count, static_cast<py::ssize_t>(width)});
  const double* input = q.data();
  double* output = result.mutable_data();
  {
    py::gil_scoped_release release;
    for (py::ssize_t i = 0; i < count; ++i) {
      const double* qi = input + i * dim;
      for (int h = 0; h < neurons; ++h) {
        const double* weights = ann.w0[0] + h * dim;
        double dot = 0.0;
        for (int d = 0; d < dim; ++d)
          dot += weights[d] * qi[d];
        const double activation = std::tanh(dot - ann.b0[0][h]);
        const double derivative = 1.0 - activation * activation;
        const double w1 = ann.w1[0][h];
        // Same w0, b0, w1 column order and product grouping as apply_ann_one_layer.
        double* row = output + i * width + h * (dim + 2);
        for (int d = 0; d < dim; ++d)
          row[d] = derivative * qi[d] * w1;
        row[dim] = -derivative * w1;
        row[dim + 1] = activation;
      }
    }
  }
  return result;
}

PYBIND11_MODULE(nep, m)
{
  m.doc() = "nep";
  py::class_<NepCalculator>(m, "NepCalculator")
    .def(py::init<std::string>())
    .def_readonly("info", &NepCalculator::info)
    .def("setAtoms", &NepCalculator::setAtoms)
    .def("setAtoms_array", [](NepCalculator& self, std::vector<int> types,
                               py::array_t<double, py::array::c_style> box,
                               py::array_t<double, py::array::c_style> xyz) {
      const int n = static_cast<int>(types.size());
      if (n <= 0 || box.ndim() != 2 || box.shape(0) != 3 || box.shape(1) != 3 ||
          xyz.ndim() != 2 || xyz.shape(0) != 3 || xyz.shape(1) != n ||
          reinterpret_cast<std::uintptr_t>(xyz.data()) % alignof(double) ||
          reinterpret_cast<std::uintptr_t>(box.data()) % alignof(double))
        throw py::value_error("Expected aligned arrays of shape (3,3) and (3,N)");
      self.setAtoms(n, std::move(types), {box.data(), box.data() + 9},
                    {xyz.data(), xyz.data() + xyz.size()});
    })
    .def("calculate", &NepCalculator::calculate)
    .def_property_readonly("_has_efs", &NepCalculator::has_efs)
    .def("_get_efs_arrays", &NepCalculator::efs_arrays, py::arg("with_virials"))
    .def("_get_latent_array", &NepCalculator::latent_array)
    .def("_get_descriptor_grad_arrays", &NepCalculator::descriptor_grad_arrays,
         py::arg("weights").noconvert())
    .def("getPotentialEnergy", &NepCalculator::getPotentialEnergy)
    .def("getForces", &NepCalculator::getForces)
    .def("getVirials", &NepCalculator::getVirials)
    .def("getDescriptors", &NepCalculator::getDescriptors)
    .def("getDescriptors_array", &NepCalculator::getDescriptors_array,
         "Return flat scaled descriptors (descriptor-major). Use one calculator per worker.")
    .def("getDescriptorsGrad", &NepCalculator::getDescriptorsGrad)
    .def("getLatent", &NepCalculator::getLatent)
    .def("getB_projection_array", &NepCalculator::getB_projection_array,
         "Return flat parameter gradients (atom-major). Use one calculator per worker.")
    .def("_geometry_width", &NepCalculator::geometry_width)
    .def("_projection_into", &NepCalculator::projection_into, py::arg("out").noconvert())
    .def("getProjectionFromDescriptors_array", &NepCalculator::getProjectionFromDescriptors_array,
         py::arg("q").noconvert(), "Compute shared-ANN parameter gradients from scaled C-contiguous FP64 descriptors.")
    .def("getB_projection", &NepCalculator::getB_projection);
}
