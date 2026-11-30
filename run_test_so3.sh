#!/bin/bash
cd /mnt/c/Users/miyukisum/code/mobbrmsd/build_so3
ctest -R test_bb_list_so3_3ddp --output-on-failure 2>&1 | tee /tmp/so3_test_out.txt
