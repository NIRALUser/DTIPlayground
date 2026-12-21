Installation & Quickstart
============================

We recommend users to make a virtual environment first using python 3.11 or newer (3.11 recommended)

For Windows users, install WSL and linux distribution (tested with ubuntu 20.04, Centos7).

* This software has dependencies on linux compiled binaries. It is recommended for Mac/Windows users to use dockerized version (Install using docker part below)


Prerequisite
~~~~~~~~~~~~~~~~~~~~~

* Python 3.11 or newer or conda environment is required

Install Using PIP (Linux/Windows WSL)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


To install (as root)::

  $ pip install --upgrade dtiplayground

To install (as user)::

  $ pip install --user --upgrade dtiplayground

Initialize::

    $ dmriplayground init

Run DTIPlaygroundLab (UI)::

    $ dmriplaygroundlab

Once launched, you can open the link in your browser and have fun.

.. image:: _static/dtilab_viewer_tract.png


Running the UI on a Remote Machine (SSH Tunnel)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``dmriplaygroundlab`` is ``dmriplayground serve --browser``. On a remote machine without a display, start the
server without the browser and reach it through an SSH tunnel. The server listens on ``127.0.0.1`` only (``--host``),
so it is not exposed to the network; keep it that way rather than using ``--host 0.0.0.0``.

On the remote machine, inside ``tmux`` or ``screen`` so that the server survives the logout::

    $ dmriplayground serve -p 6543

If port 6543 is taken (e.g. by another user's server), the next free port up to 6999 is used: check the address
the server prints and use that port on the remote side of the tunnel below.

On your local machine, open the tunnel::

    $ ssh -N -L 6543:127.0.0.1:6543 user@remote-host

and open ``http://localhost:6543`` in your local browser.

**Through a login server.** When the machine running the UI is only reachable through a login (gateway) server,
let SSH jump through it with ``-J``::

    $ ssh -J user@login-server user@ui-machine                                  # log in, start the server
    $ ssh -N -L 6543:127.0.0.1:6543 -J user@login-server user@ui-machine       # tunnel, on your local machine

or once and for all in ``~/.ssh/config`` on your local machine::

    Host login
        HostName login-server.example.edu
        User youruser

    Host uimachine
        HostName ui-machine            # the name as seen from the login server
        User youruser
        ProxyJump login
        LocalForward 6543 127.0.0.1:6543

after which ``ssh -N uimachine`` opens the tunnel. With an OpenSSH older than 7.3 (no ``-J``), use
``-o ProxyCommand="ssh -W %h:%p user@login-server"`` instead. If the login server does not allow forwarding through
it, chain two tunnels (port 6543 must then be free on the login server too, otherwise use another middle port)::

    $ ssh -t -L 6543:127.0.0.1:6543 user@login-server ssh -N -L 6543:127.0.0.1:6543 user@ui-machine


Install Using Conda (Linux/Windows WSL)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Create the environment and install::

    $ conda create -n dtienv-py311 python=3.11
    $ conda activate dtienv-py311
    $ pip install --upgrade dtiplayground
    $ dmriplayground init
    $ dmriplaygroundlab

The ``mrtrix3`` option of the MULTI_SHELL_Estimate module needs MRtrix3, which is not installed by pip. In a conda environment::

    $ conda install -c mrtrix3 mrtrix3



Install Using Docker (Linux/Windows/MacOS)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To install (with Docker)::
    
    $ docker pull niraluser/dtiplayground


Current docker image contains all the necessary tools (FSL/DTIPlaygroundTools) and configurations initialized.

To use the container::

    $ docker run -it --rm -e HOME=$HOME -v $HOME:$HOME -v <WORKDIR>:<WORKDIR> niraluser/dtiplayground

Make sure to set HOME directory when running docker container, this will install or check FSL and DTIPlaygroundTools. If omitted, it tries to install those software every execution inside of docker container which is volatile.

* If you experience error during installation of tools, remove configuration directory::

    $ rm -rf $HOME/.niral-dti


Install legacy UI (To be obsolete, Linux Only)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

PyQt based native UI has moved to different repository, if you want to use it for some reason::

    $ pip install dtiplayground-native
    $ dmriprep-ui


Installation of necessary tools
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For admins who want users to use same FSL/dtiplayground-tools preinstalled in the network, set below environment variables to the users' profile.

* FSLDIR : path to FSL root directory
* DTIPLAYGROUNDTOOLS  : path to dtiplayground-tools having `info.yml` file


This will be automatically done when initiated (or during the first run). If you want to install or use existing tools (installed via dmriplayground) , use below instructions.

Install DTIPlayground Tools (docker & docker-compose required if custom build is needed) 
* python2 should be executable. (e.g. $ python2 ). If not install python2 and link it to python2 

Default::

    $ dmriplayground init

Options::

    $ dmriplayground install-tools [-o <output directory>] [--clean-install] [--no-remove] [--nofsl] [--install-only] [--build]


If you want to use pre-installed FSL/DTIPlaygroundTools::

    $ cp <some-dir>/global_variables.yml $HOME/.niral-dti/

If you want to change paths of installed tools (such as FSL)::

    $ vi ~/.niral-dti/global_variables.yml


Note
~~~~
Build tested only on CentOS7 for now. However, it would work on most of linux systems. You don't need to install this tools everytime you upgrade dtiplayground.::

    $ dmriplayground install-tools [-o <output directory>] [--clean-install] [--no-remove] [--nofsl] [--install-only] [--build]

Default output directory is `$HOME/.niral-dti/dtiplayground-tools` if output directory option is omitted

* If `--clean-install` option is present, it removes existing software packages and temporary files first.
* If `--no-remove` option is present, it doesn't remove temporary build files after installation
* If `--nofsl` option is present, it will not install FSL.
* If `--install-only` option is present, it will not update software path file of the configuration of the current version.
* If `--build` option is present, it will build DTIPlaygroundTools with docker (docker required)

Once installed, `$HOME/.niral-dti/global_variables.yml` will have information of the tools including root path of the packages, and automatically changes software paths for the current version of dmriprep unless `--install-only` option is present.


