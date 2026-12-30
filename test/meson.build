# This file is part of xtb.
# SPDX-Identifier: LGPL-3.0-or-later
#
# xtb is free software: you can redistribute it and/or modify it under
# the terms of the Lesser GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# xtb is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# Lesser GNU General Public License for more details.
#
# You should have received a copy of the Lesser GNU General Public License
# along with xtb.  If not, see <https://www.gnu.org/licenses/>.

subdir('api')
subdir('unit')

charge_spin_methods = {
  'GFN0-xTB': ['--gfn', '0'],
  'GFN1-xTB': ['--gfn', '1'],
  'GFN2-xTB': ['--gfn', '2'],
  'GFN-FF': ['--gfnff'],
}
if tblite_dep.found()
  charge_spin_methods += {'tblite': ['--tblite']}
endif
foreach method, args : charge_spin_methods
  test('Charge and spin (' + method + ')', python, suite: 'cli', env: xtbenv,
    args: files('charge_spin.py') + [xtb_exe] + args)
endforeach
