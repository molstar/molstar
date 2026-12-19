## Model: hydrogen bonds for deuterated structures

- Fix hydrogen bonds missing for neutron structures with deuterium or tritium (e.g. 3CWH): the hydrogen-bond donor test and
  its geometry checks count bonded `D` and `T` atoms as hydrogen, so an N or O bonded to deuterium is a donor again
