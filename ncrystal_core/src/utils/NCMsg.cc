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
#include "NCrystal/internal/utils/NCWarnRecord.hh"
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
        //(no thread_local, which NCrystal avoids). An entry is either a
        //WarningCapture or, in a thread running a FactoryJobs job, the job's
        //captures. The count allows a quick check without locking in the usual
        //case of no active captures:
        struct CaptureEntry {
          std::thread::id tid;
          WarningCapture * wc;//nullptr for job captures
          const JobCaptures * jc;
        };
        struct WarningCaptures {
          std::mutex mutex;
          std::vector<CaptureEntry> active;
          std::atomic<std::size_t> count{ 0 };
        };
        WarningCaptures& getWarningCaptures()
        {
          static WarningCaptures wcs;
          return wcs;
        }
      }

      //Warnings kept by a capture, with the parts reserved for jobs and the
      //records added silently in place (each part is written by one thread
      //at a time, and read after the jobs finished):
      struct WarningSegment {
        struct Item {
          std::string msg;//unless part or rec is set
          std::shared_ptr<WarningSegment> part;//job part
          WarningRecordPtr rec;//record added silently
        };
        std::vector<Item> items;
        void flatten( VectS& out ) const
        {
          for ( auto& e : items ) {
            if ( e.part ) {
              e.part->flatten( out );
            } else if ( e.rec ) {
              for ( auto& w : e.rec->flatten() )
                out.push_back( std::move( w ) );
            } else {
              out.push_back( e.msg );
            }
          }
        }
        WarningRecordPtr record() const
        {
          WarningRecord::Entries entries;
          for ( auto& e : items ) {
            if ( e.part ) {
              auto r = e.part->record();
              if ( r )
                entries.emplace_back( std::move( r ) );
            } else if ( e.rec ) {
              entries.emplace_back( e.rec );
            } else {
              entries.emplace_back( e.msg );
            }
          }
          if ( entries.empty() )
            return nullptr;
          return std::make_shared<const WarningRecord>( std::move( entries ) );
        }
      };

      inline bool passesOn( WarningCapture::Mode m )
      {
        return m == WarningCapture::Mode::Spy || m == WarningCapture::Mode::Build;
      }

      struct CaptureAccess {
        using Slot = JobCaptures::Slot;
        using Slots = SmallVector<Slot,4>;
        //The captures of the current thread which would get a new warning,
        //innermost first (up to and including the first non-Spy one):
        static Slots targets()
        {
          Slots res;
          auto& wcs = getWarningCaptures();
          if ( !wcs.count.load( std::memory_order_relaxed ) )
            return res;
          const auto tid = std::this_thread::get_id();
          NCRYSTAL_LOCK_GUARD(wcs.mutex);
          for ( auto it = wcs.active.rbegin(); it != wcs.active.rend(); ++it ) {
            if ( it->tid != tid )
              continue;
            if ( it->wc ) {
              res.emplace_back( it->wc->m_seg, it->wc->m_mode );
              if ( !passesOn( it->wc->m_mode ) )
                return res;
              continue;
            }
            //Job captures stand for the outer captures of the queueing thread:
            for ( auto& s : it->jc->m_slots ) {
              res.push_back( s );
              if ( !passesOn( s.second ) )
                break;
            }
            return res;
          }
          return res;
        }
        static Slots& slots( JobCaptures& jc ) { return jc.m_slots; }
      };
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
  : m_mode( mode ),
    m_seg( std::make_shared<detail::WarningSegment>() )
{
  auto& wcs = detail::getWarningCaptures();
  NCRYSTAL_LOCK_GUARD(wcs.mutex);
  wcs.active.push_back( { std::this_thread::get_id(), this, nullptr } );
  ++wcs.count;
}

NC::Msg::WarningCapture::~WarningCapture()
{
  auto& wcs = detail::getWarningCaptures();
  NCRYSTAL_LOCK_GUARD(wcs.mutex);
  auto it = std::find_if( wcs.active.begin(), wcs.active.end(),
                          [this]( const detail::CaptureEntry& e )
                          { return e.wc == this; } );
  if ( it != wcs.active.end() ) {//always (no assert in a destructor)
    wcs.active.erase( it );
    --wcs.count;
  }
}

NC::VectS NC::Msg::WarningCapture::warnings() const
{
  VectS res;
  m_seg->flatten( res );
  return res;
}

NC::Msg::WarningRecordPtr NC::Msg::WarningCapture::record() const
{
  return m_seg->record();
}

bool NC::Msg::detail::anyCaptures()
{
  return getWarningCaptures().count.load( std::memory_order_relaxed ) > 0;
}

void NC::Msg::addRecordSilently( WarningRecordPtr rec )
{
  if ( !rec )
    return;
  auto targets = detail::CaptureAccess::targets();
  if ( targets.empty() || targets.front().second != WarningCapture::Mode::Build )
    return;
  auto& items = targets.front().first->items;
  for ( auto& e : items )
    if ( e.rec == rec )
      return;
  items.push_back( { std::string(), nullptr, std::move( rec ) } );
}

NC::Msg::detail::JobCaptures NC::Msg::detail::JobCaptures::snapshot()
{
  JobCaptures res;
  for ( auto& t : CaptureAccess::targets() ) {
    auto part = std::make_shared<WarningSegment>();
    t.first->items.push_back( { std::string(), part, nullptr } );
    res.m_slots.emplace_back( std::move( part ), t.second );
  }
  return res;
}

NC::Msg::detail::JobCaptures::Scope::Scope( const JobCaptures& jc )
{
  auto& wcs = getWarningCaptures();
  NCRYSTAL_LOCK_GUARD(wcs.mutex);
  wcs.active.push_back( { std::this_thread::get_id(), nullptr, &jc } );
  ++wcs.count;
}

NC::Msg::detail::JobCaptures::Scope::~Scope()
{
  //The newest job entry of this thread is ours (scopes are nested):
  auto& wcs = getWarningCaptures();
  const auto tid = std::this_thread::get_id();
  NCRYSTAL_LOCK_GUARD(wcs.mutex);
  for ( auto it = wcs.active.rbegin(); it != wcs.active.rend(); ++it ) {
    if ( it->tid == tid && it->wc == nullptr ) {
      wcs.active.erase( std::next( it ).base() );
      --wcs.count;
      return;
    }
  }
}

void NC::Msg::detail::outputMsgImpl( const char * msg, MsgType mt )
{
  if ( mt == MsgType::Warning ) {
    //Kept by the captures which get it (only written by this thread):
    bool passon = true;
    for ( auto& t : CaptureAccess::targets() ) {
      if ( t.second != WarningCapture::Mode::Quiet )
        t.first->items.push_back( { msg, nullptr, nullptr } );
      if ( !passesOn( t.second ) )
        passon = false;
    }
    if ( !passon )
      return;
  }
  auto& mh = getMsgHandler();
  NCRYSTAL_LOCK_GUARD(mh.mutex);//Protect in case of multithreading.
  if ( mh.handler )
    mh.handler( msg, mt );
  else
    defaultMsgHandler( msg, mt );
}
