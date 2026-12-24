#!/usr/bin/env python
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
#<LicenseText>
#
# CitcomS.py by Eh Tan, Eun-seo Choi, and Pururav Thoutireddy.
# Copyright (C) 2002-2005, California Institute of Technology.
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 2 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program; if not, write to the Free Software
# Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
#
#</LicenseText>
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#


def controller(name="controller", facility="controller"):
    return Controller(name, facility)


from pyre.components.Component import Component
import journal

class Controller(Component):

    output_ready_version = 1
    storage_pause_version = 1


    def __init__(self, name, facility):
        Component.__init__(self, name, facility)

        self.done = False
        self.solver = None
        return


    # Set these attributes as read-only properties, so that they are
    # always in accordance with their counterparts in the C code
    clock = property(lambda self: self.solver.t)
    dt = property(lambda self: self.solver.dt)
    step = property(lambda self: self.solver.step)


    def initialize(self, app):
        self.solver = app.solver
        import os, time
        start = time.time() if os.environ.get("PICES_TIMING") == "1" else None
        self.solver.initialize(app)
        initialized = time.time() - start if start is not None else 0.
        self._m1_timing = _M1Timing(self.solver)
        self._m1_timing.initialization = initialized
        return



    def launch(self, app):
        '''Setup initial conditions.
        '''
        # Step 0 or the restored checkpoint is separate from the march.
        self._m1_timing.begin()
        self.solver.launch(app)

        # do io for 0th step
        self.save()
        self._m1_timing.end(startup=True)

        ### XXX: if stokes: advection tracers and terminate
        return



    def march(self, totalTime=0, steps=0):
        """explicit time loop"""

        if steps and self.step >= steps:
            self.endSimulation()
            return

        while 1:

            self._m1_timing.begin()

            # notify solver we are starting a new timestep
            self.startTimestep()

            # compute an acceptable timestep
            dt = self.stableTimestep()

            # advance to the next step by dt
            self.advance(dt)

            # notify solver we finished a timestep
            self.endTimestep(totalTime, steps)

            # do io
            self.save()
            self._m1_timing.end()

            # are we done?
            if self.done:
                break

        # end of time advance loop

        # Notify solver we are done
        self.endSimulation()

        return


    def startTimestep(self):
        self.solver.newStep()
        return


    def stableTimestep(self):
        dt = self.solver.stableTimestep()
        return dt


    def advance(self, dt):
        self.solver.advance(dt)
        return


    def endTimestep(self, totalTime, steps):
        # are we done?
        if steps and self.step >= steps:
            self.done = True
        if totalTime and self.clock >= totalTime:
            self.done = True

        # solver can terminate time marching by returning True
        self.done = self.solver.endTimestep(self.done)

        return



    def endSimulation(self):
        self.solver.endSimulation()
        return



    def save(self):
        import os
        field_frequency = self.inventory.monitoringFrequency
        profile_frequency = self.inventory.profileMonitoringFrequency
        checkpoint_frequency = self.inventory.checkpointFrequency
        # Opt-in motion experiment: preserve the pre-event replay states.
        if os.environ.get("PICES_MOTION_AUDIT") == "1" and self.solver.step in (80, 90):
            checkpoint_frequency = 1
        CBF_frequency = self.inventory.monitoringFrequency_CBF
        if CBF_frequency < 0:
            CBF_frequency = field_frequency

        # endTimestep has already accepted the final state. Override only
        # this save, leaving the inherited CBF cadence and inventory intact.
        terminal_frequencies = None
        if self.done and self.solver.inventory.tsolver.inventory.energy_solver == "pices":
            field_frequency = int(field_frequency > 0)
            profile_frequency = int(profile_frequency > 0 and bool(
                self.solver.inventory.output.inventory.profile_optional.strip()))
            checkpoint_frequency = int(checkpoint_frequency > 0 and
                self.solver.inventory.tsolver.inventory.pices_checkpoint)
            terminal_frequencies = (field_frequency, profile_frequency, checkpoint_frequency)

        self.solver.save(field_frequency)
        self.solver.save_profiles(profile_frequency)
        self.solver.checkpoint(checkpoint_frequency)
        self.solver.save_q_CBF(CBF_frequency)
        self.publishOutputReady(CBF_frequency, terminal_frequencies)
        if os.environ.get("CITCOMS_STORAGE_CONTROL"):
            self.storagePause()
        return


    def storagePause(self):
        """All ranks stop after completed output; rank zero acknowledges once.

        Control files are outside scratch. Both barriers are unconditional for
        opted-in runs, so a request arriving between ranks cannot split the MPI
        collective sequence. Python 2.6 compatible; no model state is changed.
        """
        import os
        import json
        import time
        directory = os.environ["CITCOMS_STORAGE_CONTROL"]
        communicator = self.solver.communicator
        communicator.barrier()
        if communicator.rank == 0:
            request = os.path.join(directory, "request.json")
            if os.path.exists(request):
                stream = open(request)
                try:
                    token = json.load(stream)["token"]
                finally:
                    stream.close()
                target = os.path.join(directory, "solver.paused.json")
                stream = open(target + ".tmp", "w")
                try:
                    json.dump({"token": token, "step": self.step}, stream)
                    stream.flush()
                    os.fsync(stream.fileno())
                finally:
                    stream.close()
                os.rename(target + ".tmp", target)
                while os.path.exists(request):
                    time.sleep(0.2)
        communicator.barrier()
        return


    def publishOutputReady(self, CBF_frequency, terminal_frequencies=None):
        """Opt-in online processing: publish only after every writer returns.

        Python 2.6 compatible. The TA launcher supplies a fresh run-local
        directory. No postprocessor is called from an MPI solver rank.
        """
        import os
        directory = os.environ.get("CITCOMS_OUTPUT_READY_DIR")
        if not directory:
            return
        step = self.step
        streams = []
        if terminal_frequencies is None:
            fields = self.inventory.monitoringFrequency
            profiles = self.inventory.profileMonitoringFrequency
        else:
            fields, profiles, checkpoint = terminal_frequencies
        for name, frequency in (
                ("caps", fields),
                ("profiles", profiles),
                ("cbf", CBF_frequency)):
            # A fresh P4 state has no accepted heat residual. A restored
            # positive step does, and must still publish its paired archive.
            if name == "cbf" and step == 0 and os.environ.get("CITCOMS_CBF_BINARY") == "1":
                continue
            if frequency > 0 and step % frequency == 0:
                streams.append(name)
        if not streams and terminal_frequencies is None:
            return
        # All field/profile/checkpoint/CBF writers have closed their files.
        self.solver.communicator.barrier()
        if self.solver.communicator.rank != 0:
            return
        import json
        import sys
        notice = {"version": 1, "step": step, "streams": streams}
        if terminal_frequencies is not None:
            notice.update(terminal=True, checkpoint=bool(checkpoint))
        temporary = os.path.join(directory, ".%d.tmp" % step)
        try:
            stream = open(temporary, "w")
            try:
                json.dump(notice, stream)
                stream.flush()
                os.fsync(stream.fileno())
            finally:
                stream.close()
            os.rename(temporary, os.path.join(directory, "%d.json" % step))
        except (IOError, OSError) as error:
            # Diagnostics must not terminate a production solve.
            sys.stderr.write("OUTPUT_READY_FAILED step=%d: %s\n" % (step, error))
        return



    class Inventory(Component.Inventory):

        import pyre.inventory

        monitoringFrequency = pyre.inventory.int("monitoringFrequency", default=100)
        profileMonitoringFrequency = pyre.inventory.int("profileMonitoringFrequency", default=100)
        checkpointFrequency = pyre.inventory.int("checkpointFrequency", default=100)
        monitoringFrequency_CBF = pyre.inventory.int("monitoringFrequency_CBF", default=-1)


class _M1Timing(object):
    """Python 2.6 compatible, rank-local wall times; no synchronization added."""
    def __init__(self, solver):
        import os
        import time
        self.solver = solver
        self.enabled = os.environ.get("PICES_TIMING") == "1"
        self.active = False
        self.now = time.time
        if not self.enabled:
            return
        import json
        self.dumps = json.dumps
        self.stream = open(os.path.join(os.environ["PICES_TIMING_DIR"],
                           "python_rank_%04d.jsonl" % solver.communicator.rank), "w", 1048576)
        for name in ("stableTimestep", "advectTemperature", "advectTracers", "solveVelocities",
                     "save", "save_profiles", "save_q_CBF", "checkpoint"):
            self.wrap(solver, name, name)
        self.wrap(solver.inventory.visc, "updateMaterial", "material_update")
        self.wrap(solver.inventory.bc, "updatePlateVelocity", "plate_velocity_update")

    def wrap(self, obj, name, label):
        original = getattr(obj, name)
        def measured(*args, **kwargs):
            if not self.active:
                return original(*args, **kwargs)
            start = self.now()
            try:
                return original(*args, **kwargs)
            finally:
                self.values[label] = self.values.get(label, 0.0) + (self.now() - start)
        setattr(obj, name, measured)

    def begin(self):
        if self.enabled:
            self.values = {}
            self.start = self.now()
            self.active = True

    def end(self, startup=False):
        if not self.enabled:
            return
        elapsed = self.now() - self.start
        if startup:
            elapsed += self.initialization
            self.values["initialize"] = self.initialization
        self.active = False
        self.stream.write(self.dumps(dict(step=self.solver.step,
            rank=self.solver.communicator.rank, total=elapsed, stages=self.values)) + "\n")
        self.stream.flush()
