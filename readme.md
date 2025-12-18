This program wrap regular unit cell outside the core config

and construct the Si-distorted structures if desired

The stretagy is to hollow up the host config atoms that fall right in the range of the core config

(here, the trick is to keep the inner boundary host atoms so that we do not need bother by the inner core atom shift things)

and when copy the core config, replace the atom type if desired

input file

```bash
cat >make_doped_shell.input<<EOF
core.config
id_core atom_core 
host.config 
id_host atom_host # so that |ratom-r(id_host)|\in|ratom-r(id_core)|
output.config
EOF
```
