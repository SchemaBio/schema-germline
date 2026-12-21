version 1.2

struct TaskRuntime {
    String container
    Int cpu
    String memory
}

struct MetaFasta {
    Array[String] members
    Array[File] read_1
    Array[File] read_2
}
