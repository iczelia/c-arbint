#  Copyright (C) 2026 Kamila Szewczyk
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU Affero General Public License as published
#  by the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU Affero General Public License for more details.
#
#  You should have received a copy of the GNU Affero General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""Wrap lines of generated C at 80 columns."""

def wrap(lines, width=80):
  out = []
  for line in '\n'.join(lines).split('\n'):
    body = line.lstrip(' ')
    ind = len(line) - len(body)
    if len(line) <= width or body.startswith(('"', '/*')):
      out.append(line)
      continue
    sep = ';  ' if body.startswith('(void)') else ', '
    head = ''
    if body.startswith(': '):
      head, body = ': ', body[2:]
    items = body.split(sep)
    hang = ' ' * (ind + len(head))
    cur = ' ' * ind + head + items[0]
    for it in items[1:]:
      if len(cur) + len(sep) + len(it) <= width:
        cur += sep + it
      else:
        out.append(cur + sep.rstrip())
        cur = hang + it
    out.append(cur)
  return out
