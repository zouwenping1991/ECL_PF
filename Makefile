# -- Author's Note ------------------------------------------------------------
#
# Well, it's not the worst Makefile I've ever written...
#
#
.DEFAULT_GOAL := all

# -- Uncomment these two variables, and set the correct path, to support HDF5 mass spec formats (.mz5 and .mzMLb)
#HDF5 = -DMZP_HDF
#HDF5_DIR = ../hdf5-1.14.0/hdf5

C = gcc
CC = g++

ifdef HDF5
CFLAGS = -O3 -std=c++11 -I. -I./include -I$(HDF5_DIR)/include -I/opt/homebrew/opt/sqlite/include -D_LARGEFILE_SOURCE -D_FILE_OFFSET_BITS=64 -DGCC -DHAVE_EXPAT_CONFIG_H $(HDF5)
SFLAGS = -O3 -std=c++11 -shared -fPIC -g -I. -I./include -I/opt/homebrew/opt/sqlite/include -D_LARGEFILE_SOURCE -D_FILE_OFFSET_BITS=64 -DGCC -DHAVE_EXPAT_CONFIG_H $(HDF5)
else
CFLAGS = -O3 -std=c++11 -I. -I./include -I/opt/homebrew/opt/sqlite/include -D_LARGEFILE_SOURCE -D_FILE_OFFSET_BITS=64 -DGCC -DHAVE_EXPAT_CONFIG_H
SFLAGS = -O3 -std=c++11 -shared -fPIC -g -I. -I./include -I/opt/homebrew/opt/sqlite/include -D_LARGEFILE_SOURCE -D_FILE_OFFSET_BITS=64 -DGCC -DHAVE_EXPAT_CONFIG_H
endif

LDFLAGS = -L/opt/homebrew/opt/sqlite/lib
LIBS = -lsqlite3
LITEFLAGS = -D_NOSQLITE

SOVER = 84
RELVER = $(SOVER).0.1

SRC_DIR  := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))
BUILD_SRC = $(SRC_DIR)/src
BUILD_DIR = $(SRC_DIR)/obj
BUILD_LIC = $(SRC_DIR)/lic

# Make build/staging directories. Should be used as a "order-only" prerequisite
# (prefixed with a "|" ) on any build rules.
$(BUILD_DIR)/ :
	mkdir -p $(BUILD_DIR)
	mkdir -p $(BUILD_LIC)
	
	

# -- Global build rules -------------------------------------------------------
#
# Rules for all packages of the MSToolkit.
#

.PHONY: all clean realclean
all       : expat zlib mstoolkit mzparser sqlite lib MSSingleScan
clean     : expat-clean zlib-clean mstoolkit-clean mzparser-clean mzimltools-clean sqlite-clean lib-clean MSSingleScan-clean
realclean : expat-realclean zlib-realclean mstoolkit-realclean mzparser-realclean mzimltools-realclean sqlite-realclean lib-realclean MSSingleScan-realclean rc

# -- Expat XML Parser ---------------------------------------------------------
#
# Expat is an XML parser library written in C. It is a stream-oriented parser in
# which an application registers handlers for things the parser might find in
# the XML document (like start tags).  Released under the MIT license.
#
# http://expat.sourceforge.net/
#
EXPAT_VER := expat-2.2.9
EXPAT_SRC := $(BUILD_SRC)/$(EXPAT_VER)
EXPAT_DST := /opt/homebrew/opt/expat/lib/libexpat.dylib
EXPAT_DSO := -L/opt/homebrew/opt/expat/lib -lexpat
EXPAT_LIC := $(BUILD_LIC)/$(EXPAT_VER)/COPYING

.PHONY : expat 
expat :
	@echo "Skipping expat source build (using system-installed expat"

# $(EXPAT_LIC) : $(EXPAT_SRC)/$(notdir $(EXPAT_LIC))| $(MKDIR)
#	mkdir -p $(BUILD_LIC)/$(EXPAT_VER)
#	cp $^ $@

expat-clean :
ifneq (,$(wildcard $(EXPAT_SRC)/Makefile))
	make -C $(EXPAT_SRC) clean
endif

expat-realclean : expat-clean
	rm -rf $(EXPAT_LIC) $(EXPAT_DST) $(BUILD_DIR)/libexpat.la $(BUILD_DIR)/libexpat.so* $(BUILD_DIR)/bin $(BUILD_DIR)/man



# -- zlib compression library -------------------------------------------------
#
# A Massively Spiffy Yet Delicately Unobtrusive Compression Library
# (Also Free, Not to Mention Unencumbered by Patents)
# (Not Related to the Linux zlibc Compressing File-I/O Library)
#
# http://zlib.net/
#
ZLIB_VER := zlib-1.2.11
ZLIB_SRC := $(BUILD_SRC)/$(ZLIB_VER)
ZLIB_SRCB := $(wildcard $(ZLIB_SRC)/*.c)
ZLIB_DST := /opt/homebrew/opt/zlib/lib/libz.dylib
ZLIB_LIC := $(BUILD_LIC)/$(ZLIB_VER)/README
ZLIB_DSO := -L/opt/homebrew/opt/zlib/lib -lz

.PHONY : zlib zlib-clean zlib-realclean

zlib : 
	@echo "Skipping zlib build – using system-installed zlib"

#$(ZLIB_LIC) : $(ZLIB_SRC)/$(notdir $(ZLIB_LIC))| $(MKDIR)
#	mkdir -p $(BUILD_LIC)/$(ZLIB_VER)
#	cp $^ $@

zlib-clean :
ifneq (,$(wildcard $(ZLIB_SRC)/Makefile))
	make -C $(ZLIB_SRC) clean
endif

zlib-realclean : zlib-clean
	rm -rf $(ZLIB_LIC) $(ZLIB_DST) $(BUILD_DIR)/libz.so*
	

# -- MSToolkit  ---------------------------------------------------------------
#
# The core MSToolkit files, but skip RAWReader on Linux systems
#
#
MSTOOLKIT_SRCDIR = $(BUILD_SRC)/MSToolkit/
MSTOOLKIT_DSTDIR = $(BUILD_DIR)/
MSTOOLKIT_SRC = $(filter-out $(BUILD_SRC)/MSToolkit/RAWReader.cpp, $(wildcard $(BUILD_SRC)/MSToolkit/*.cpp))
MSTOOLKIT_DST = $(patsubst ${MSTOOLKIT_SRCDIR}%.cpp, ${MSTOOLKIT_DSTDIR}%.o, $(MSTOOLKIT_SRC))
MSTOOLKIT_DSO = $(patsubst ${MSTOOLKIT_SRCDIR}%.cpp, ${MSTOOLKIT_DSTDIR}%.lo, $(MSTOOLKIT_SRC))
MSTOOLKIT_DSTLITE = $(patsubst ${MSTOOLKIT_SRCDIR}%.cpp, ${MSTOOLKIT_DSTDIR}%_lite.o, $(MSTOOLKIT_SRC))
MSTOOLKIT_DSOLITE = $(patsubst ${MSTOOLKIT_SRCDIR}%.cpp, ${MSTOOLKIT_DSTDIR}%_lite.lo, $(MSTOOLKIT_SRC))

.PHONY : mstoolkit

mstoolkit : $(MSTOOLKIT_DST) $(MSTOOLKIT_DSO) $(MSTOOLKIT_DSTLITE) $(MSTOOLKIT_DSOLITE)
	ar rcs $(BUILD_DIR)/libmst.a $(MSTOOLKIT_DST)
	ar rcs $(BUILD_DIR)/libmstlite.a $(MSTOOLKIT_DSTLITE)

$(MSTOOLKIT_DST) : | $(BUILD_DIR)/
$(MSTOOLKIT_DST) : $(MSTOOLKIT_DSTDIR)%.o : $(MSTOOLKIT_SRCDIR)%.cpp
	$(CC) $(CFLAGS) $< -c -o $@

$(MSTOOLKIT_DSO) : $(MSTOOLKIT_DSTDIR)%.lo : $(MSTOOLKIT_SRCDIR)%.cpp
	$(CC) $(SFLAGS) $< -c -o $@
	
$(MSTOOLKIT_DSTLITE) : $(MSTOOLKIT_DSTDIR)%_lite.o : $(MSTOOLKIT_SRCDIR)%.cpp
	$(CC) $(CFLAGS) $(LITEFLAGS) $< -c -o $@
	
$(MSTOOLKIT_DSOLITE) : $(MSTOOLKIT_DSTDIR)%_lite.lo : $(MSTOOLKIT_SRCDIR)%.cpp
	$(CC) $(SFLAGS) $(LITEFLAGS) $< -c -o $@
	
mstoolkit-clean :
	rm -rf $(MSTOOLKIT_DST) $(MSTOOLKIT_DSTLITE) $(MSTOOLKIT_DSO) $(MSTOOLKIT_DSOLITE)

mstoolkit-realclean : mstoolkit-clean
	rm -rf $(MSTOOLKIT_DST) $(MSTOOLKIT_DSTLITE) $(MSTOOLKIT_DSO) $(MSTOOLKIT_DSOLITE) $(BUILD_DIR)/libmst.a $(BUILD_DIR)/libmstlite.a
	

# -- mzParser  ---------------------------------------------------------------
#
# for reading the many TPP formats, with its own interface (and a RAMP interface)
#
#
MZPARSER_SRCDIR = $(BUILD_SRC)/mzParser/
MZPARSER_DSTDIR = $(BUILD_DIR)/
MZPARSER_SRC = $(filter-out $(BUILD_SRC)/mzParser/mzMLReader.cpp, $(wildcard $(BUILD_SRC)/mzParser/*.cpp))
MZPARSER_DST = $(patsubst ${MZPARSER_SRCDIR}%.cpp, ${MZPARSER_DSTDIR}%.o, $(MZPARSER_SRC))
MZPARSER_DSO = $(patsubst ${MZPARSER_SRCDIR}%.cpp, ${MZPARSER_DSTDIR}%.lo, $(MZPARSER_SRC))

.PHONY : mzparser

mzparser : $(MZPARSER_DST) $(MZPARSER_DSO)
	ar rcs $(BUILD_DIR)/libmzparser.a $(MZPARSER_DST)
	$(CC) $(SFLAGS) $(LDFLAGS) $(LIBS) -o $(BUILD_DIR)/libmzparser.$(RELVER).dylib \
		-Wl,-install_name,libmzparser.$(SOVER).dylib \
		$(MZPARSER_DSO) \
		-L/opt/homebrew/opt/zlib/lib -lz \
		/opt/homebrew/opt/expat/lib/libexpat.dylib \
		-L/opt/homebrew/opt/sqlite/lib -lsqlite3 -Wl,-rpath,/opt/homebrew/opt/sqlite/lib \
		-I/opt/homebrew/opt/zlib/include \
		-I/opt/homebrew/opt/expat/include
	ln -sf $(BUILD_DIR)/libmzparser.so.$(RELVER) $(BUILD_DIR)/libmzparser.so.$(SOVER)
	ln -sf $(BUILD_DIR)/libmzparser.so.$(SOVER) $(BUILD_DIR)/libmzparser.so
	
$(MZPARSER_DST) : | $(BUILD_DIR)/
$(MZPARSER_DST) : $(MZPARSER_DSTDIR)%.o : $(MZPARSER_SRCDIR)%.cpp
	$(CC) $(CFLAGS) $< -c -o $@
	
$(MZPARSER_DSO) : $(MZPARSER_DSTDIR)%.lo : $(MZPARSER_SRCDIR)%.cpp
	$(CC) $(SFLAGS) $< -c -o $@
	
mzparser-clean :
	rm -rf $(MZPARSER_DST) $(MZPARSER_DSO)

mzparser-realclean : mzparser-clean
	rm -rf $(MZPARSER_DST) $(MZPARSER_DSO) $(BUILD_DIR)/libmzparser.a $(BUILD_DIR)/libmzparser.so*
	

# -- mzIMLTools  ---------------------------------------------------------------
#
# mzIdentMLTools is a c++ style interface for reading and writing mzID files
#
#
MZIMLTOOLS_SRCDIR = $(BUILD_SRC)/mzIMLTools/
MZIMLTOOLS_DSTDIR = $(BUILD_DIR)/
MZIMLTOOLS_SRC = $(wildcard $(BUILD_SRC)/mzIMLTools/*.cpp)
MZIMLTOOLS_DST = $(patsubst ${MZIMLTOOLS_SRCDIR}%.cpp, ${MZIMLTOOLS_DSTDIR}%.o, $(MZIMLTOOLS_SRC))
MZIMLTOOLS_DSO = $(patsubst ${MZIMLTOOLS_SRCDIR}%.cpp, ${MZIMLTOOLS_DSTDIR}%.lo, $(MZIMLTOOLS_SRC))

.PHONY : mzimltools

mzimltools : 
	@echo "Skipping mzimltools (no object files defined)"

$(MZIMLTOOLS_DST) : | $(BUILD_DIR)/
$(MZIMLTOOLS_DST) : $(MZIMLTOOLS_DSTDIR)%.o : $(MZIMLTOOLS_SRCDIR)%.cpp
	$(CC) $(CFLAGS) $< -c -o $@
	
$(MZIMLTOOLS_DSO) : $(MZIMLTOOLS_DSTDIR)%.lo : $(MZIMLTOOLS_SRCDIR)%.cpp
	$(CC) $(SFLAGS) $< -c -o $@
	
mzimltools-clean :
	rm -rf $(MZIMLTOOLS_DST) $(MZIMLTOOLS_DSO) 

mzimltools-realclean : mzimltools-clean
	rm -rf $(MZIMLTOOLS_DST) $(MZIMLTOOLS_DSO) $(BUILD_DIR)/libmzimltools.a
	

# -- SQLite  ---------------------------------------------------------------
#
# SQLite is a C-language library that implements a small, fast, 
# self-contained, high-reliability, full-featured, SQL database engine.
# It is public domain (no license), and I don't know if its features are
# still needed by the folks who asked for it in the MSToolkit.
#
# https://www.sqlite.org/
#
SQLITE_VER := sqlite-3.32.1
SQLITE_SRCDIR = /opt/homebrew/opt/sqlite/include
SQLITE_DSTDIR = $(BUILD_DIR)/
SQLITE_SRC = $(wildcard $(SQLITE_SRCDIR)/*.c)
SQLITE_DST = $(patsubst $(SQLITE_SRCDIR)/%.c, $(SQLITE_DSTDIR)/%.o, $(SQLITE_SRC))
SQLITE_DSO = -L/opt/homebrew/opt/sqlite/lib -lsqlite3

.PHONY : sqlite

sqlite :
	@echo "Linking to system SQLite3..."
	ln -sf /opt/homebrew/opt/sqlite/lib/libsqlite3.dylib $(BUILD_DIR)/libsqlite3.dylib
	
$(SQLITE_DST) : | $(BUILD_DIR)/
$(SQLITE_DST) : $(SQLITE_DSTDIR)%.o : $(SQLITE_SRCDIR)%.c
	$(C) -O3 -fPIC -I. -I./include -I/opt/homebrew/opt/sqlite/include \
    -D_LARGEFILE_SOURCE -D_FILE_OFFSET_BITS=64 -DGCC -DHAVE_EXPAT_CONFIG_H $< -c -o $@
	
$(SQLITE_DSO) : $(SQLITE_DSTDIR)%.lo : $(SQLITE_SRCDIR)%.c
	$(C) -O3 -fPIC -I. -I./include -I/opt/homebrew/opt/sqlite/include \
    -D_LARGEFILE_SOURCE -D_FILE_OFFSET_BITS=64 -DGCC -DHAVE_EXPAT_CONFIG_H $< -c -o $@
	
sqlite-clean :
	rm -rf $(SQLITE_DST)

sqlite-realclean : sqlite-clean
	rm -rf $(SQLITE_DST) $(BUILD_DIR)/libsqlite.a
	

# -- Libraries  ----------------------------------------------------------
#
# The static libmstoolkit.a and shared libmstoolkit.so (I think)
# not sure how to link expat into the shared library.
#
#
.PHONY : lib

lib : expat zlib mstoolkit mzparser mzimltools sqlite
	$(file >mstoolkit.mri,create libmstoolkit.a)
	$(file >>mstoolkit.mri,addlib /opt/homebrew/opt/expat/lib/libexpat.dylib)
	$(file >>mstoolkit.mri,addlib -lz)
	$(file >>mstoolkit.mri,addlib obj/libmst.a)
	$(file >>mstoolkit.mri,addlib obj/libmzparser.a)
	$(file >>mstoolkit.mri,addlib obj/libmzimltools.a)
	$(file >>mstoolkit.mri,addlib -lsqlite3)
ifdef HDF5
	$(file >>mstoolkit.mri,addlib $(HDF5_DIR)/lib/libhdf5.a)
	$(file >>mstoolkit.mri,addlib $(HDF5_DIR)/lib/libhdf5_cpp.a)
endif
	$(file >>mstoolkit.mri,save)
	$(file >>mstoolkit.mri,end)
	$(file >mstoolkitlite.mri,create libmstoolkitlite.a)
	$(file >>mstoolkitlite.mri,addlib /opt/homebrew/opt/expat/lib/libexpat.dylib)
	$(file >>mstoolkitlite.mri,addlib -lz)
	$(file >>mstoolkitlite.mri,addlib obj/libmstlite.a)
	$(file >>mstoolkitlite.mri,addlib obj/libmzparser.a)
	$(file >>mstoolkitlite.mri,addlib obj/libmzimltools.a)
ifdef HDF5
	$(file >>mstoolkitlite.mri,addlib $(HDF5_DIR)/lib/libhdf5.a)
	$(file >>mstoolkitlite.mri,addlib $(HDF5_DIR)/lib/libhdf5_cpp.a)
endif
	$(file >>mstoolkitlite.mri,save)
	$(file >>mstoolkitlite.mri,end)
		ar rcs obj/libmstoolkit.a obj/libmst.a obj/libmzparser.a
		ar rcs obj/libmstoolkitlite.a obj/libmstlite.a obj/libmzparser.a
	$(CC) $(SFLAGS) $(LDFLAGS) $(LIBS) -o libmstoolkit.$(RELVER).dylib -Wl,-install_name,libmstoolkit.$(SOVER).dylib $(MSTOOLKIT_DSO) $(MZPARSER_DSO) $(MZIMLTOOLS_DSO) $(EXPAT_DSO) $(ZLIB_DSO) $(SQLITE_DSO)
	ln -sf libmstoolkit.$(RELVER).dylib libmstoolkit.$(SOVER).dylib
	ln -sf libmstoolkit.$(SOVER).dylib libmstoolkit.dylib
	$(CC) $(SFLAGS) $(LDFLAGS) $(LIBS) -o libmstoolkitlite.$(RELVER).dylib -Wl,-install_name,libmstoolkitlite.$(SOVER).dylib $(MSTOOLKIT_DSO) $(MZPARSER_DSO) $(MZIMLTOOLS_DSO) $(EXPAT_DSO) $(ZLIB_DSO)
	ln -sf libmstoolkitlite.$(RELVER).dylib libmstoolkitlite.$(SOVER).dylib
	ln -sf libmstoolkitlite.$(SOVER).dylib libmstoolkitlite.dylib

lib-clean :
	rm -rf libmstoolkit.a libmstoolkitlite.a libmstoolkit.so* libmstoolkitlite.so*

lib-realclean : lib-clean
	rm -rf libmstoolkit.a libmstoolkitlite.a libmstoolkit.so* libmstoolkitlite.so*
	
	
# -- MSSingleScan  ----------------------------------------------------------
#
# Simple example program that utilizes the MSToolkit
#
#
.PHONY : MSSingleScan

MSSingleScan : lib
ifdef HDF5
	$(CC) $(CFLAGS) $(LITEFLAGS) $(LDFLAGS) $(LIBS) $(SRC_DIR)/MSSingleScanSrc/MSSingleScan.cpp -L. -l:libmstoolkitlite.a -ldl -o MSSingleScan
else
	$(CC) $(CFLAGS) $(LITEFLAGS) $(LDFLAGS) $(LIBS) $(SRC_DIR)/MSSingleScanSrc/MSSingleScan.cpp -L. -lmstoolkitlite -o MSSingleScan
endif

MSSingleScan-clean :
	rm -rf MSSingleScan

MSSingleScan-realclean : lib-clean
	rm -rf MSSingleScan

	
# -- cleanup  ----------------------------------------------------------
#
#
.PHONY : rc

rc:
	rm -rf $(BUILD_DIR) $(BUILD_LIC)
