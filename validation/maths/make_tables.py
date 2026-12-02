#!/usr/bin/env python3
"""Writes the tables of src/gmath.rs from glibc's data files.
Usage: make_tables.py <dir with e_exp_data.c, e_log_data.c and e_pow_log_data.c of glibc 2.39>  > tables.txt
The output is the block between the BEGIN TABLES and END TABLES lines of src/gmath.rs."""
import re, struct, sys
d = sys.argv[1]
def bits(x): return struct.unpack('<Q', struct.pack('<d', x))[0]
def block(text, start, end):
    a = text.index(start); return text[a:text.index(end, a)]
exp = open(d + '/e_exp_data.c').read()
tab = block(exp, '.tab = {', '#endif')
u = [int(x, 16) for x in re.findall(r'0x[0-9a-f]+', tab)]
assert len(u) == 256 and u[1] == 0x3ff0000000000000
print('const EXP_TAB: [u64; 256] = [')
for i in range(0, 256, 4): print('    ' + ' '.join('0x%016x,' % x for x in u[i:i+4]))
print('];')
log = open(d + '/e_log_data.c').read()
tab = block(log, '.tab = {', '#endif')
pairs = re.findall(r'\{(-?0x[0-9a-fp.+-]+),\s*(-?0x[0-9a-fp.+-]+)\}', tab)
assert len(pairs) == 128
print('const LOG_TAB: [[u64; 2]; 128] = [')
for a, b in pairs: print('    [0x%016x, 0x%016x],' % (bits(float.fromhex(a)), bits(float.fromhex(b))))
print('];')
def consts(name, text):
    v = [float.fromhex(x) for x in re.findall(r'^(-?0x[0-9a-fp.+-]+),', text, re.M)]
    print('const %s: [u64; %d] = [%s];' % (name, len(v), ', '.join('0x%016x' % bits(x) for x in v)))
    return v
assert len(consts('LOG_B', block(log, '.poly1 = {', '#endif'))) == 11
assert len(consts('LOG_A', block(log, '.poly = {', '#endif'))) == 5
assert len(consts('EXP_C', block(exp, '.poly = {', '#endif'))) == 4
pw = open(d + '/e_pow_log_data.c').read()
trip = re.findall(r'^A\((-?0x[0-9a-fp.+-]+),\s*(-?0x[0-9a-fp.+-]+),\s*(-?0x[0-9a-fp.+-]+)\)', pw, re.M)
assert len(trip) == 128
print('const POW_TAB: [[u64; 3]; 128] = [')
for t in trip: print('    [' + ', '.join('0x%016x' % bits(float.fromhex(x)) for x in t) + '],')
print('];')
pa = [float.fromhex(a) * (float(b) if b else 1.0) for a, b in re.findall(r'^(-?0x[0-9a-fp.+-]+)(?: \* (-?\d+))?,', block(pw, '.poly = {', '#endif'), re.M)]
assert len(pa) == 7
print('const POW_A: [u64; 7] = [%s];' % ', '.join('0x%016x' % bits(x) for x in pa))
for n, v in [('INV_LN2_N', float.fromhex('0x1.71547652b82fep0') * 128), ('NEG_LN2_HI_N', float.fromhex('-0x1.62e42fefa0000p-8')),
             ('NEG_LN2_LO_N', float.fromhex('-0x1.cf79abc9e3b3ap-47')), ('LN2_HI', float.fromhex('0x1.62e42fefa3800p-1')),
             ('LN2_LO', float.fromhex('0x1.ef35793c76730p-45'))]:
    print('const %s: u64 = 0x%016x;' % (n, bits(v)))
