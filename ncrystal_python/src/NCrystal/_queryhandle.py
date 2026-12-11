
################################################################################
##                                                                            ##
##  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   ##
##                                                                            ##
##  Copyright 2015-2026 NCrystal developers                                   ##
##                                                                            ##
##  Licensed under the Apache License, Version 2.0 (the "License");           ##
##  you may not use this file except in compliance with the License.          ##
##  You may obtain a copy of the License at                                   ##
##                                                                            ##
##      http://www.apache.org/licenses/LICENSE-2.0                            ##
##                                                                            ##
##  Unless required by applicable law or agreed to in writing, software       ##
##  distributed under the License is distributed on an "AS IS" BASIS,         ##
##  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  ##
##  See the License for the specific language governing permissions and       ##
##  limitations under the License.                                            ##
##                                                                            ##
################################################################################

"""

Internal handles of objects kept in the C++ layer between queries (cf.
QueryImpl::addHandle in NCQueryImpl.hh).

"""

__all__ = []

import weakref as _weakref


def _release( hid ):
    #Releases the C++ query handle hid (never fails and never touches the C
    #error state, since it may run in a finalizer at any time):
    from ._chooks import _get_raw_cfcts
    _get_raw_cfcts()['release_queryhandle']( hid )

class QueryHandle:
    #Owns the C++ query handle with id hid (a string like '17'), released by
    #.release(), at the end of a with-block, or when garbage collected.

    def __init__( self, hid ):
        assert isinstance( hid, str ) and hid
        #Calls _release(hid) exactly once: when called explicitly, when self
        #is garbage collected, or at exit. Holds no reference to self:
        self.__fin = _weakref.finalize( self, _release, hid )

    def hid( self ):
        #The id (checked, so never one already released by this object):
        p = self.__fin.peek()
        if p is None:
            from .core import NCLogicError
            raise NCLogicError( 'Invalid query handle (already released)' )
        return p[2][0]

    def release( self ):
        self.__fin()

    def __enter__( self ):
        return self

    def __exit__( self, *exc ):
        self.release()
