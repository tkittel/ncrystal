////////////////////////////////////////////////////////////////////////////////
//                                                                            //
//  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   //
//                                                                            //
//  Copyright 2015-2026 NCrystal developers                                   //
//                                                                            //
//  Licensed under the Apache License, Version 2.0 (the "License");           //
//  you may not use this file except in compliance with the License.          //
//  You may obtain a copy of the License at                                   //
//                                                                            //
//      http://www.apache.org/licenses/LICENSE-2.0                            //
//                                                                            //
//  Unless required by applicable law or agreed to in writing, software       //
//  distributed under the License is distributed on an "AS IS" BASIS,         //
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  //
//  See the License for the specific language governing permissions and       //
//  limitations under the License.                                            //
//                                                                            //
////////////////////////////////////////////////////////////////////////////////

#include "NCrystal/internal/utils/NCMsg.hh"
#include <iostream>
#include <thread>

namespace NC = NCrystal;

namespace NCRYSTAL_NAMESPACE {
  namespace Msg {
    namespace detail {
      namespace {
        struct MsgHandler {
          std::mutex mutex;
          MsgHandlerFct_t handler;
        };
        MsgHandler& getMsgHandler()
        {
          static MsgHandler mh;
          return mh;
        }
        //Active warning captures with the ids of their threads, newest last
        //(no thread_local, which NCrystal avoids). The count allows a quick
        //check without locking in the usual case of no active captures:
        struct WarningCaptures {
          std::mutex mutex;
          std::vector<std::pair<std::thread::id,WarningCapture*>> active;
          std::atomic<std::size_t> count{ 0 };
        };
        WarningCaptures& getWarningCaptures()
        {
          static WarningCaptures wcs;
          return wcs;
        }
      }
    }
  }
}

void NC::Msg::setMsgHandler( MsgHandlerFct_t fct )
{
  auto& mh = detail::getMsgHandler();
  NCRYSTAL_LOCK_GUARD(mh.mutex);
  mh.handler = std::move(fct);
}

namespace NCRYSTAL_NAMESPACE {
  namespace Msg {
    namespace {
      void defaultMsgHandler( const char * msg, MsgType mt )
      {
        switch( mt ) {
        case MsgType::RawOutput:
          std::cout << msg << std::flush;//NB: Do not append newline!
          break;
        case MsgType::Info:
          std::cout << "NCrystal: " << msg << std::endl;
          break;
        case MsgType::Warning:
          std::cout << "NCrystal WARNING: " << msg << std::endl;
          break;
        default:
          nc_assert_always(false);
        };
      }
    }
  }
}

NC::Msg::WarningCapture::WarningCapture( Mode mode )
  : m_mode( mode )
{
  auto& wcs = detail::getWarningCaptures();
  NCRYSTAL_LOCK_GUARD(wcs.mutex);
  wcs.active.emplace_back( std::this_thread::get_id(), this );
  ++wcs.count;
}

NC::Msg::WarningCapture::~WarningCapture()
{
  auto& wcs = detail::getWarningCaptures();
  NCRYSTAL_LOCK_GUARD(wcs.mutex);
  auto it = std::find_if( wcs.active.begin(), wcs.active.end(),
                          [this]( const std::pair<std::thread::id,
                                  WarningCapture*>& e )
                          { return e.second == this; } );
  if ( it != wcs.active.end() ) {//always (no assert in a destructor)
    wcs.active.erase( it );
    --wcs.count;
  }
}

bool NC::Msg::WarningCapture::detail_capture( const char * msg )
{
  if ( m_mode != Mode::Quiet )
    m_warnings.emplace_back( msg );
  return m_mode != Mode::Spy;
}

void NC::Msg::detail::outputMsgImpl( const char * msg, MsgType mt )
{
  if ( mt == MsgType::Warning ) {
    auto& wcs = getWarningCaptures();
    if ( wcs.count.load( std::memory_order_relaxed ) ) {
      //The innermost active capture of this thread, if any (only this
      //thread uses it, so it can be called after unlocking):
      WarningCapture * wc = nullptr;
      {
        const auto tid = std::this_thread::get_id();
        NCRYSTAL_LOCK_GUARD(wcs.mutex);
        for ( auto it = wcs.active.rbegin(); it != wcs.active.rend(); ++it ) {
          if ( it->first == tid ) {
            wc = it->second;
            break;
          }
        }
      }
      if ( wc && wc->detail_capture( msg ) )
        return;
    }
  }
  auto& mh = getMsgHandler();
  NCRYSTAL_LOCK_GUARD(mh.mutex);//Protect in case of multithreading.
  if ( mh.handler )
    mh.handler( msg, mt );
  else
    defaultMsgHandler( msg, mt );
}
