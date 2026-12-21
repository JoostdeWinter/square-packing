# Recorded spot checks

These rows were rerun on the same host. Compare the archived integers with the main records using the commands below. Each verify.py command regenerates the selected classes, writing to a new file. Run the commands from the parent folder of this note. The sample tables play no role in the full replay.

## retry-six.csv

All 4 classes matched, with 6,206 terminal states. The sample took 41.87 search CPU seconds. The corresponding original rows took 42.09 search CPU seconds.

~~~sh
python3 -IB compare.py samples/retry-six.csv --subset --exact-subset
python3 -IB verify.py --jobs 4 --try-six --chains --penalty 135 --limit 1300 --classes 697 1640 2178 2627 --out my-retry-six.csv
python3 -IB compare.py my-retry-six.csv --subset --exact-subset
~~~

## native-main.csv

All 76 classes matched, with 62,456 terminal states. The sample took 333.30 search CPU seconds. The corresponding original rows took 390.69 search CPU seconds.

~~~sh
python3 -IB compare.py samples/native-main.csv --subset
python3 -IB verify.py --jobs 6 --classes 7 26 146 173 184 201 248 261 262 290 376 428 431 442 466 507 509 525 561 624 634 674 698 756 784 822 827 903 999 1012 1075 1084 1174 1201 1242 1368 1373 1381 1402 1418 1421 1471 1499 1617 1639 1645 1651 1680 1738 1745 1809 1877 1919 1939 1941 1964 1977 2021 2082 2095 2116 2148 2198 2246 2299 2301 2368 2404 2438 2439 2505 2509 2572 2622 2632 2729 --out my-native-main.csv
python3 -IB compare.py my-native-main.csv --subset
~~~

## portable-main.csv

All 8 classes matched, with 5,437 terminal states. The sample took 64.46 search CPU seconds. The corresponding original rows took 31.79 search CPU seconds. The native and portable configurations differ in more than one flag.

~~~sh
python3 -IB compare.py samples/portable-main.csv --subset
python3 -IB verify.py --jobs 2 --plain --portable --classes 172 206 461 1062 1691 2072 2162 2692 --out my-portable-main.csv
python3 -IB compare.py my-portable-main.csv --subset
~~~

## sanitized-main.csv

All 5 classes matched, with 921 terminal states. The sample took 29.68 search CPU seconds. The corresponding original rows took 6.49 search CPU seconds.

~~~sh
python3 -IB compare.py samples/sanitized-main.csv --subset
python3 -IB verify.py --jobs 2 --ubsan --controls --classes 172 461 1691 2162 2692 --out my-sanitized-main.csv
python3 -IB compare.py my-sanitized-main.csv --subset
~~~

## chains-six.csv

All 8 classes matched, with 19,842 terminal states. The sample took 168.56 search CPU seconds. The corresponding original rows took 134.91 search CPU seconds.

~~~sh
python3 -IB compare.py samples/chains-six.csv --subset --exact-subset
python3 -IB verify.py --jobs 2 --exact-subset --controls --classes 150 258 550 628 1044 1203 1554 2331 --out my-chains-six.csv
python3 -IB compare.py my-chains-six.csv --subset --exact-subset
~~~

## portable-six.csv

All 5 classes matched, with 3,503 terminal states. The sample took 52.09 search CPU seconds. The corresponding original rows took 14.43 search CPU seconds. The native and portable configurations differ in more than one flag.

~~~sh
python3 -IB compare.py samples/portable-six.csv --subset --exact-subset
python3 -IB verify.py --jobs 2 --exact-subset --plain --portable --controls --classes 150 550 1203 1934 2331 --out my-portable-six.csv
python3 -IB compare.py my-portable-six.csv --subset --exact-subset
~~~
