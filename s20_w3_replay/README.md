# Independent replay: auxiliary point covers in SquareMath #1227

This check concerns W3 in the review of the proposed proof of s(20)=5. It checks all 141 auxiliary rack uses on the closed side-five board. It is not a replay of the enumeration, center enclosures, or final elimination certificates, and it does not certify the full proof.

## Replay

Run `node w3-aux-replay.mjs data` with Node.js 20 or later. No dependencies or network access are needed once the five input files are present. The checker verifies each Git blob digest against the input pin:

https://github.com/JoostdeWinter/square-packing/tree/97eaa74bf7f18730136682ca3f39b1ca7aecb27d/s20_proof/data

The checker shares the rack coordinates with the submitted proof, but not its geometry implementation, caches, enclosures or pass/fail receipts. The 22 negative controls each remove one base rack mark. A failed check is a refusal to certify, not by itself a witness.

## Provenance

The checker was produced in ChatGPT. It is a separate JavaScript implementation using exact BigInt arithmetic. It reads the five pinned coordinate files and does not execute the original verification code. Whether the session that wrote it had previously seen the submitted source cannot be established, so this replay makes no claim of clean-room independence.

## Method

The board centers at any angle lie in an inset square. Away from the axes, the checker uses rational half-angle intervals, an inward-rounded square core in the interval midpoint frame, and outward-rounded bounds for the inset domain. Merged rectangular mark neighborhoods cover every vertical strip.

Near the axes, it uses the exact rotating frame. Rational functions in the half-angle are cleared of positive denominators; Bernstein coefficient signs verify cut order, mark-interval overlaps and board-slice coverage over entire intervals. Axis endpoints follow from continuity and a finite closed cover. Reflecting across a board diagonal reduces the other endpoint to the same chart.
