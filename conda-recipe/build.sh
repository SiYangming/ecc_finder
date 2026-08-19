#!/bin/bash
mkdir -p ${PREFIX}/bin
cp -r ${SRC_DIR}/*.py ${PREFIX}/bin/
chmod +x ${PREFIX}/bin/*.py
