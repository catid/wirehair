/*
 * Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
 * BSD-3-Clause License.
 *
 * Fixed-size, non-resizable, GIL-atomic revocable Py_buffer exporter for
 * wirehair_v3.ReservedSlot staging storage (CPython >= 3.10).
 */

#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stddef.h>
#include <string.h>

static unsigned char g_wh3_empty_byte = 0u;
static PyObject *g_str_obj = NULL;
static PyObject *g_str_release = NULL;

typedef struct {
    PyObject_HEAD
    unsigned char *buf;
    Py_ssize_t capacity;
    Py_ssize_t exports;
    int revoked;
    int inited;
    PyObject *token;
    PyObject *weakreflist;
} Wh3SlotBufferObject;

static PyObject *slotbuf_new(PyTypeObject *type, PyObject *args, PyObject *kwds) {
    if (kwds != NULL && PyDict_GET_SIZE(kwds) != 0) {
        PyErr_SetString(PyExc_TypeError, "_SlotBuffer takes no keyword arguments");
        return NULL;
    }
    PyObject *cap_obj = NULL;
    PyObject *token_obj = NULL;
    if (!PyArg_UnpackTuple(args, "_SlotBuffer", 2, 2, &cap_obj, &token_obj)) {
        return NULL;
    }
    if (PyBool_Check(cap_obj)) {
        PyErr_SetString(PyExc_TypeError, "boolean value is not a valid capacity");
        return NULL;
    }
    Py_ssize_t capacity = PyNumber_AsSsize_t(cap_obj, PyExc_OverflowError);
    if (capacity == -1 && PyErr_Occurred()) {
        return NULL;
    }
    if (capacity < 0) {
        PyErr_SetString(PyExc_ValueError, "capacity must be non-negative");
        return NULL;
    }
    if (Py_TYPE(token_obj) != &PyBaseObject_Type) {
        PyErr_SetString(PyExc_TypeError, "revocation token must be an exact object() instance");
        return NULL;
    }

    Wh3SlotBufferObject *self = (Wh3SlotBufferObject *)type->tp_alloc(type, 0);
    if (self == NULL) {
        return NULL;
    }
    self->buf = NULL;
    self->capacity = 0;
    self->exports = 0;
    self->revoked = 0;
    self->inited = 0;
    self->weakreflist = NULL;
    Py_INCREF(token_obj);
    self->token = token_obj;

    if (capacity > 0) {
        self->buf = (unsigned char *)PyMem_Calloc((size_t)capacity, 1u);
        if (self->buf == NULL) {
            Py_DECREF(self);
            return PyErr_NoMemory();
        }
    }
    self->capacity = capacity;
    return (PyObject *)self;
}

static int slotbuf_init(PyObject *obj, PyObject *args, PyObject *kwds) {
    (void)args;
    (void)kwds;
    Wh3SlotBufferObject *self = (Wh3SlotBufferObject *)obj;
    if (self->inited) {
        PyErr_SetString(PyExc_BufferError, "ReservedSlot staging buffer cannot be resized");
        return -1;
    }
    self->inited = 1;
    return 0;
}

static void slotbuf_dealloc(PyObject *obj) {
    Wh3SlotBufferObject *self = (Wh3SlotBufferObject *)obj;
    self->revoked = 1;
    self->capacity = 0;
    if (self->buf != NULL) {
        PyMem_Free(self->buf);
        self->buf = NULL;
    }
    Py_CLEAR(self->token);
    if (self->weakreflist != NULL) {
        PyObject_ClearWeakRefs(obj);
    }
    Py_TYPE(obj)->tp_free(obj);
}

static int slotbuf_getbuffer(PyObject *obj, Py_buffer *view, int flags) {
    if (view == NULL) {
        PyErr_SetString(PyExc_BufferError, "NULL buffer view");
        return -1;
    }
    Wh3SlotBufferObject *self = (Wh3SlotBufferObject *)obj;
    if (self->revoked) {
        PyErr_SetString(PyExc_BufferError, "ReservedSlot staging buffer has been revoked");
        return -1;
    }
    if (self->exports == PY_SSIZE_T_MAX) {
        PyErr_SetString(PyExc_BufferError, "too many active exports on ReservedSlot staging buffer");
        return -1;
    }
    void *ptr = (self->capacity > 0 && self->buf != NULL)
                    ? (void *)self->buf
                    : (void *)&g_wh3_empty_byte;
    int rc = PyBuffer_FillInfo(view, obj, ptr, self->capacity, 0, flags);
    if (rc == 0) {
        self->exports += 1;
    }
    return rc;
}

static void slotbuf_releasebuffer(PyObject *obj, Py_buffer *view) {
    (void)view;
    Wh3SlotBufferObject *self = (Wh3SlotBufferObject *)obj;
    if (self->exports > 0) {
        self->exports -= 1;
    }
}

static Py_ssize_t slotbuf_length(PyObject *obj) {
    Wh3SlotBufferObject *self = (Wh3SlotBufferObject *)obj;
    return self->revoked ? 0 : self->capacity;
}

static PyObject *slotbuf_revoke_and_snapshot(PyObject *obj, PyObject *args) {
    Wh3SlotBufferObject *self = (Wh3SlotBufferObject *)obj;
    PyObject *token_obj = NULL;
    PyObject *mv_obj = NULL;
    PyObject *dbytes_obj = NULL;
    if (!PyArg_UnpackTuple(args, "revoke_and_snapshot", 3, 3,
                           &token_obj, &mv_obj, &dbytes_obj)) {
        return NULL;
    }
    if (token_obj != self->token) {
        PyErr_SetString(PyExc_PermissionError, "invalid revocation token");
        return NULL;
    }
    if (!(PyMemoryView_Check(mv_obj) && Py_TYPE(mv_obj) == &PyMemoryView_Type)) {
        PyErr_SetString(PyExc_TypeError, "expected exact memoryview");
        return NULL;
    }
    if (PyBool_Check(dbytes_obj)) {
        PyErr_SetString(PyExc_TypeError, "boolean value is not valid for dbytes");
        return NULL;
    }
    Py_ssize_t dbytes = PyNumber_AsSsize_t(dbytes_obj, PyExc_OverflowError);
    if (dbytes == -1 && PyErr_Occurred()) {
        return NULL;
    }
    if (dbytes < -1) {
        PyErr_SetString(PyExc_ValueError, "dbytes must be >= -1");
        return NULL;
    }

    /* Pre-allocate return tuple AND output bytes buffer BEFORE inspecting or
       mutating exports so neither OOM nor GC-triggered collection can occur
       between mv_obj.release() and permanent revocation. */
    PyObject *ret = PyTuple_New(2);
    if (ret == NULL) {
        return NULL;
    }
    PyObject *payload = NULL;
    if (dbytes >= 0) {
        payload = PyBytes_FromStringAndSize(NULL, dbytes);
        if (payload == NULL) {
            Py_DECREF(ret);
            return NULL;
        }
    } else {
        Py_INCREF(Py_None);
        payload = Py_None;
    }

    if (self->revoked) {
        Py_DECREF(payload);
        Py_DECREF(ret);
        PyErr_SetString(PyExc_BufferError, "ReservedSlot staging buffer already revoked");
        return NULL;
    }
    if (dbytes >= 0 && dbytes > self->capacity) {
        Py_DECREF(payload);
        Py_DECREF(ret);
        PyErr_SetString(PyExc_ValueError, "dbytes exceeds staging buffer capacity");
        return NULL;
    }

    PyObject *owner = PyObject_GetAttr(mv_obj, g_str_obj);
    int is_released = 0;
    if (owner == NULL) {
        if (PyErr_ExceptionMatches(PyExc_ValueError)) {
            PyErr_Clear();
            is_released = 1;
        } else {
            Py_DECREF(payload);
            Py_DECREF(ret);
            return NULL;
        }
    } else {
        int same_owner = (owner == obj);
        Py_DECREF(owner);
        if (!same_owner) {
            Py_DECREF(payload);
            Py_DECREF(ret);
            PyErr_SetString(PyExc_ValueError, "memoryview does not belong to this _SlotBuffer");
            return NULL;
        }
    }

    if (!is_released) {
        /* Fast reject: if another independent export is already active,
           keep mv_obj alive untouched and return (False, mv_obj). */
        if (self->exports > 1) {
            Py_DECREF(payload);
            Py_INCREF(Py_False);
            Py_INCREF(mv_obj);
            PyTuple_SET_ITEM(ret, 0, Py_False);
            PyTuple_SET_ITEM(ret, 1, mv_obj);
            return ret;
        }
        if (self->exports <= 0) {
            Py_DECREF(payload);
            Py_DECREF(ret);
            PyErr_SetString(PyExc_SystemError, "_SlotBuffer export count underflow");
            return NULL;
        }
        PyObject *rel_res = PyObject_CallMethodNoArgs(mv_obj, g_str_release);
        if (rel_res == NULL) {
            Py_DECREF(payload);
            Py_DECREF(ret);
            return NULL;
        }
        Py_DECREF(rel_res);
    }

    if (self->exports != 0) {
        /* Derived memoryview slices or external buffer exports remain active. */
        Py_DECREF(payload);
        PyObject *new_mv = PyMemoryView_FromObject(obj);
        if (new_mv == NULL) {
            Py_DECREF(ret);
            return NULL;
        }
        Py_INCREF(Py_False);
        PyTuple_SET_ITEM(ret, 0, Py_False);
        PyTuple_SET_ITEM(ret, 1, new_mv);
        return ret;
    }

    /* Zero exports remain; all return objects are already allocated so this
       critical section is infallible and performs zero Python allocations. */
    self->revoked = 1;
    if (dbytes > 0 && self->buf != NULL) {
        memcpy(PyBytes_AS_STRING(payload), self->buf, (size_t)dbytes);
    }
    if (self->buf != NULL) {
        PyMem_Free(self->buf);
        self->buf = NULL;
    }
    self->capacity = 0;

    Py_INCREF(Py_True);
    PyTuple_SET_ITEM(ret, 0, Py_True);
    PyTuple_SET_ITEM(ret, 1, payload);
    return ret;
}

static PyBufferProcs slotbuf_as_buffer = {
    .bf_getbuffer = slotbuf_getbuffer,
    .bf_releasebuffer = slotbuf_releasebuffer,
};

static PySequenceMethods slotbuf_as_sequence = {
    .sq_length = slotbuf_length,
};

static PyMethodDef slotbuf_methods[] = {
    {
        "revoke_and_snapshot",
        slotbuf_revoke_and_snapshot,
        METH_VARARGS,
        "Atomically release slot memoryview, verify zero remaining exports, "
        "optionally snapshot dbytes into immutable bytes, and permanently revoke."
    },
    {NULL, NULL, 0, NULL},
};

static PyTypeObject Wh3SlotBufferType = {
    PyVarObject_HEAD_INIT(NULL, 0)
    .tp_name = "wirehair_v3._slot_buffer._SlotBuffer",
    .tp_basicsize = sizeof(Wh3SlotBufferObject),
    .tp_itemsize = 0,
    .tp_dealloc = slotbuf_dealloc,
    .tp_as_sequence = &slotbuf_as_sequence,
    .tp_as_buffer = &slotbuf_as_buffer,
    .tp_flags = Py_TPFLAGS_DEFAULT,
    .tp_doc = "Fixed-size non-resizable revocable staging buffer for ReservedSlot.",
    .tp_weaklistoffset = offsetof(Wh3SlotBufferObject, weakreflist),
    .tp_methods = slotbuf_methods,
    .tp_init = slotbuf_init,
    .tp_new = slotbuf_new,
};

static PyModuleDef slotbuf_module = {
    PyModuleDef_HEAD_INIT,
    .m_name = "_slot_buffer",
    .m_doc = "Fixed-size non-resizable revocable Py_buffer exporter for wirehair_v3.ReservedSlot.",
    .m_size = -1,
};

PyMODINIT_FUNC PyInit__slot_buffer(void) {
    if (g_str_obj == NULL) {
        g_str_obj = PyUnicode_InternFromString("obj");
        if (g_str_obj == NULL) {
            return NULL;
        }
    }
    if (g_str_release == NULL) {
        g_str_release = PyUnicode_InternFromString("release");
        if (g_str_release == NULL) {
            return NULL;
        }
    }
    if (PyType_Ready(&Wh3SlotBufferType) < 0) {
        return NULL;
    }
    PyObject *m = PyModule_Create(&slotbuf_module);
    if (m == NULL) {
        return NULL;
    }
    Py_INCREF(&Wh3SlotBufferType);
    if (PyModule_AddObject(m, "_SlotBuffer", (PyObject *)&Wh3SlotBufferType) < 0) {
        Py_DECREF(&Wh3SlotBufferType);
        Py_DECREF(m);
        return NULL;
    }
    return m;
}
