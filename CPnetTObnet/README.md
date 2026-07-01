# CP-net to Boolean Network Converter

This program converts a deterministic multi-valued CP-net into a Boolean network.

## Idea

At a high level:

- each CP-net variable is encoded with Boolean data bits,
- each variable also gets one control bit,
- the control bit activates the update of that variable,
- the data bits move toward the preferred value given by the CP-net preference rule,
- when the target is reached, the control bit turns off again.

## Input Format

The program now expects CP-net files written with `VAR` and `PREF` lines.

### Variable declarations

Each variable is declared like this:


VAR x1 : 0,1


This means:

- variable name: `x1`
- domain: `0`, `1`

### Preference rules

Each conditional preference rule is written like this:

PREF x3 : x1=0 : 1 > 0
PREF x3 : x1=1 : 0 > 1


This means:

- if `x1 = 0`, then `x3` prefers `1`
- if `x1 = 1`, then `x3` prefers `0`

For a variable with no parents, use `TRUE`:


PREF x1 : TRUE : 0 > 1

The converter uses the first value on the right side of `>` as the preferred value.

## Rules For A Valid Input File

- Every variable must be declared with a `VAR` line before it appears in a `PREF` line.
- Every `PREF` line belongs to exactly one variable.
- If a variable has parents, every possible parent assignment must appear.
- The order of parents must stay the same in all `PREF` lines for the same variable.
- The preferred value must belong to the domain declared in the matching `VAR` line.

## Example

The file CP5.txt is a valid input in the new format.

A small example is:
VAR x1 : 0,1
VAR x2 : 0,1
VAR x3 : 0,1

PREF x1 : TRUE : 0 > 1
PREF x2 : TRUE : 1 > 0
PREF x3 : x1=0 : 1 > 0
PREF x3 : x1=1 : 0 > 1


## How To Run

From the project folder, run:

$ python CP-net_TO_bnet.py "CP5.txt" -o output.bnet

This reads CP5.txt and writes the generated Boolean network to output.bnet.
