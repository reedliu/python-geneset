#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <cmath>
#include <limits>

#include <fsttable.h>
#include <columnfactory.h>
#include <interface/fststore.h>

static PyObject* text(const std::string& value) {
    PyObject* decoded = PyUnicode_DecodeUTF8(value.data(), value.size(), "strict");
    if (decoded == nullptr && PyErr_ExceptionMatches(PyExc_UnicodeDecodeError)) {
        PyErr_Clear();
        decoded = PyUnicode_DecodeLatin1(value.data(), value.size(), nullptr);
    }
    return decoded;
}

static PyObject* read_pair_table(PyObject*, PyObject* args) {
    const char* path;
    if (!PyArg_ParseTuple(args, "s", &path)) return nullptr;

    try {
        FstStore store(path);
        ColumnFactory factory;
        FstTable table;
        StringArray selected;
        StringColumn names;
        std::vector<int> keys;
        store.fstRead(table, nullptr, 1, -1, &factory, keys, &selected, &names);
        if (table.NrOfColumns() != 2) {
            throw std::runtime_error("Expected two columns in a gene-set table");
        }

        std::shared_ptr<DestructableObject> columns[2];
        FstColumnType types[2];
        for (int column = 0; column < 2; ++column) {
            std::string name, annotation;
            short scale;
            table.GetColumn(column, columns[column], types[column], name, scale, annotation);
            if (types[column] != FstColumnType::CHARACTER &&
                types[column] != FstColumnType::INT_32 &&
                types[column] != FstColumnType::DOUBLE_64) {
                throw std::runtime_error("Unsupported column type in gene-set table");
            }
        }
        const auto cell = [&](int column, uint64_t row) -> PyObject* {
            if (types[column] == FstColumnType::CHARACTER) {
                return text((*std::static_pointer_cast<StringVector>(columns[column])->StrVec())[row]);
            }
            if (types[column] == FstColumnType::INT_32) {
                int value = std::static_pointer_cast<IntVector>(columns[column])->Data()[row];
                if (value != std::numeric_limits<int>::min()) return text(std::to_string(value));
            } else {
                double value = std::static_pointer_cast<DoubleVector>(columns[column])->Data()[row];
                // R snapshots sometimes store NCBI Gene IDs as whole-number doubles.
                if (std::isfinite(value) && std::abs(value) < 9.22e18 && value == std::trunc(value)) {
                    return text(std::to_string(static_cast<long long>(value)));
                }
            }
            PyErr_SetString(PyExc_ValueError, "Invalid numeric identifier in gene-set table");
            return nullptr;
        };
        PyObject* rows = PyList_New(table.NrOfRows());
        if (rows == nullptr) return nullptr;
        for (uint64_t row = 0; row < table.NrOfRows(); ++row) {
            PyObject* pair = PyTuple_New(2);
            if (pair == nullptr) { Py_DECREF(rows); return nullptr; }
            PyList_SET_ITEM(rows, row, pair);
            for (int column = 0; column < 2; ++column) {
                PyObject* value = cell(column, row);
                if (value == nullptr) { Py_DECREF(rows); return nullptr; }
                PyTuple_SET_ITEM(pair, column, value);
            }
        }
        return rows;
    } catch (const std::exception& error) {
        PyErr_SetString(PyExc_ValueError, error.what());
    } catch (const char* error) {
        PyErr_SetString(PyExc_ValueError, error);
    } catch (...) {
        PyErr_SetString(PyExc_ValueError, "Invalid geneset FST file");
    }
    return nullptr;
}

static PyMethodDef methods[] = {
    {"read_pairs", read_pair_table, METH_VARARGS, "Read the two columns of a gene-set snapshot."},
    {nullptr, nullptr, 0, nullptr},
};

static PyModuleDef module = {PyModuleDef_HEAD_INIT, "_fst", nullptr, -1, methods};
PyMODINIT_FUNC PyInit__fst() { return PyModule_Create(&module); }
