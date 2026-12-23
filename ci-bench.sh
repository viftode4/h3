set -eo pipefail
nproc
cmake -S . -B bpr -DCMAKE_BUILD_TYPE=Release -DBUILD_BENCHMARKS=ON >/dev/null
cmake --build bpr -j4 >/dev/null
ctest --test-dir bpr -j4 --output-on-failure > ctest-pr.txt 2>&1; echo PR_CTEST_RC=$?; grep -E 'tests passed|tests failed' ctest-pr.txt
git fetch -q https://github.com/uber/h3 master
git worktree add -q /tmp/mst FETCH_HEAD
cmake -S /tmp/mst -B bmst -DCMAKE_BUILD_TYPE=Release -DBUILD_BENCHMARKS=ON >/dev/null
cmake --build bmst -j4 >/dev/null
ctest --test-dir bmst -j4 > ctest-mst.txt 2>&1; echo MST_CTEST_RC=$?; grep -E 'tests passed|tests failed' ctest-mst.txt
for i in 1 2 3; do
  echo "round $i PR"; $(find bpr -name benchmarkH3Api -type f | head -1) 2>&1 | grep -i "cellToLatLng"
  echo "round $i master"; $(find bmst -name benchmarkH3Api -type f | head -1) 2>&1 | grep -i "cellToLatLng"
done
