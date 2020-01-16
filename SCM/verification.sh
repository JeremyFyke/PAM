#!/bin/bash

test_case=$1

rm -f ${test_case}_out.nc.sha1
sha1sum ${test_case}_out.nc > ${test_case}_out.nc.sha1
test_case_sha=$(<${test_case}_out.nc.sha1)

if [[ -f test_cases/${test_case}/${test_case}_out.nc.sha1 ]] 
then
    baseline_sha=$(<test_cases/${test_case}/${test_case}_out.nc.sha1)
else
    echo "File test_cases/${test_case}/${test_case}_out.nc.sha1 does not exist."
    exit 1
fi

casediff=$(diff <(echo "$baseline_sha") <(echo "$test_case_sha"))

if [ "$casediff" != "" ]; then
  echo "$test_case checksum verification failed"
  exit 1
fi
echo "$test_case checksum verification passed"

rm -f ${test_case}_out.nc.sha1

