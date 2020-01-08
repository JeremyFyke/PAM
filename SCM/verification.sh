#!/bin/bash

test_case=$1

baseline_sha=$(<test_cases/${test_case}/${test_case}_out.nc.sha1)
test_case_sha=$(<${test_case}_out.nc.sha1)

casediff=$(diff <(echo "$baseline_sha") <(echo "$test_case_sha"))

if [ "$casediff" != "" ]; then
  echo "$test_case checksum verification failed"
  exit 1
fi
echo "$test_case checksum verification passed"
