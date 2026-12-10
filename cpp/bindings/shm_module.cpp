#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

#include <boost/interprocess/managed_shared_memory.hpp>
#include <boost/interprocess/allocators/allocator.hpp>

#include <cstring>
#include <string>

class SharedMemoryDouble
{

private:

    std::unique_ptr<boost::interprocess::managed_shared_memory> shm_;
    double* data_;
    std::size_t size_;

public:

    SharedMemoryDouble(std::size_t size,const char* arrayName, const char* sharedMemoryObjectName)
        : size_(size)
    {
        shm_ = std::make_unique<boost::interprocess::managed_shared_memory>(boost::interprocess::open_only, sharedMemoryObjectName);
        data_ = shm_->construct<double>(arrayName)[size_]();
    }

    pybind11::array_t<double> read()
    {
        return pybind11::array_t<double>(size_,data_);
    }

    void write(pybind11::array_t<double> input)
    {
        pybind11::buffer_info info = input.request();
        if (info.size != size_)
        {
            throw std::runtime_error("Size mismatch");
        }
        std::memcpy(data_, info.ptr, size_ * sizeof(double));
    }

    std::size_t size() const
    {
        return size_;
    }

    static void cleanup(const char* name)
    {
        boost::interprocess::shared_memory_object::remove(name);
    }

    static void createSharedMemoryObject(const char* name, int numberOfDoubles)
    {
        boost::interprocess::shared_memory_object::remove(name);
        std::make_unique<boost::interprocess::managed_shared_memory>(boost::interprocess::create_only, name, numberOfDoubles * sizeof(double) + 1024);
    }
};

class SharedMemoryInt
{

private:

    std::unique_ptr<boost::interprocess::managed_shared_memory> shm_;
    int* data_;
    std::size_t size_;

public:

    SharedMemoryInt(std::size_t size,const char* arrayName, const char* sharedMemoryObjectName)
        : size_(size)
    {
        shm_ = std::make_unique<boost::interprocess::managed_shared_memory>(boost::interprocess::open_only, sharedMemoryObjectName);
        data_ = shm_->construct<int>(arrayName)[size_]();
    }

    pybind11::array_t<int> read()
    {
        return pybind11::array_t<int>(size_,data_);
    }

    void write(pybind11::array_t<int> input)
    {
        pybind11::buffer_info info = input.request();
        if (info.size != size_)
        {
            throw std::runtime_error("Size mismatch");
        }
        std::memcpy(data_, info.ptr, size_ * sizeof(int));
    }

    std::size_t size() const
    {
        return size_;
    }

    static void cleanup(const char* name)
    {
        boost::interprocess::shared_memory_object::remove(name);
    }

    static void createSharedMemoryObject(const char* name, int numberOfInts)
    {
        boost::interprocess::shared_memory_object::remove(name);
        std::make_unique<boost::interprocess::managed_shared_memory>(boost::interprocess::create_only, name, numberOfInts * sizeof(int) + 1024);
    }
};

PYBIND11_MODULE(shm_module, m)
{
    pybind11::class_<SharedMemoryDouble>(m, "SharedMemoryDouble")
        .def(pybind11::init<std::size_t,const char*, const char*>(),
             pybind11::arg("size"),
             pybind11::arg("arrayName"),
             pybind11::arg("sharedMemoryObjectName"))
        .def("read", &SharedMemoryDouble::read)
        .def("write", &SharedMemoryDouble::write)
        .def("size", &SharedMemoryDouble::size)
        .def_static("cleanup", &SharedMemoryDouble::cleanup)
        .def_static("createSharedMemoryObject", &SharedMemoryDouble::createSharedMemoryObject);

    pybind11::class_<SharedMemoryInt>(m, "SharedMemoryInt")
        .def(pybind11::init<std::size_t,const char*, const char*>(),
             pybind11::arg("size"),
             pybind11::arg("arrayName"),
             pybind11::arg("sharedMemoryObjectName"))
        .def("read", &SharedMemoryInt::read)
        .def("write", &SharedMemoryInt::write)
        .def("size", &SharedMemoryInt::size)
        .def_static("cleanup", &SharedMemoryInt::cleanup)
        .def_static("createSharedMemoryObject", &SharedMemoryInt::createSharedMemoryObject);
}
